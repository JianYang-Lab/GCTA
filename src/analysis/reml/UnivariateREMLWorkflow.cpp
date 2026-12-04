#include "analysis/reml/UnivariateREMLWorkflow.h"

#include "analysis/grm/DenseGRM.h"
#include "analysis/grm/GRMAlignment.h"
#include "analysis/grm/GRMManipulation.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/reml/REMLAnalysis.h"
#include "analysis/reml/REMLBending.h"
#include "analysis/reml/REMLCaseControl.h"
#include "analysis/reml/REMLComponentNames.h"
#include "analysis/reml/REMLDesign.h"
#include "analysis/reml/REMLDiagonal.h"
#include "analysis/reml/REMLEnvironment.h"
#include "analysis/reml/REMLInput.h"
#include "analysis/reml/REMLReducedModel.h"
#include "analysis/reml/REMLReport.h"
#include "analysis/reml/REMLResidual.h"
#include "analysis/reml/REMLSampleLayout.h"
#include "analysis/reml/WithinFamilyREML.h"

#include "data/individual/IdMap.h"
#include "data/individual/formats/AnnotationFile.h"
#include "data/individual/formats/IdList.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <cstddef>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

template <typename Scalar>
using Matrix = reml_analysis::Matrix<Scalar>;
template <typename Scalar>
using Vector = reml_analysis::Vector<Scalar>;

// The legacy fit held the GRM, its counts and the sample bookkeeping in gcta
// members; the driver keeps the same live state locally.
template <typename Scalar>
struct State {
    grm_merge::Samples samples_;
    std::vector<int> sex_;
    std::vector<std::string> grm_ids_;
    Matrix<Scalar> grm_;
    Eigen::MatrixXf counts_;
};

// The legacy reader initialized sex only when it also initialized the IDs, and
// the univariate fit cleared the counts once the single-GRM steps were done.
template <typename Scalar>
void read_grm_ids(const std::string& grm_file, bool out_id_log, State<Scalar>& state) {
    const bool initialize = state.samples_.id_map_.empty();
    grm_merge::IdFile ids = grm_merge::read_ids(grm_file, out_id_log, state.samples_);
    if (initialize) state.sex_.resize(state.samples_.family_ids_.size());
    state.grm_ids_ = std::move(ids.ids_);
}

template <typename Scalar>
void read_grm(const univariate_reml_workflow::Options& options,
              const std::string& grm_file, bool out_id_log, bool dont_read_counts,
              State<Scalar>& state) {
    read_grm_ids(grm_file, out_id_log, state);
    dense_grm::MatrixData data = dense_grm::read(
        grm_file, static_cast<int>(state.grm_ids_.size()), options.input_binary_,
        dont_read_counts, options.within_family_);
    // The reader returns a double matrix; the legacy assignment stored it in the
    // eigen matrix, which is float in single-precision builds.
    state.grm_ = data.matrix_.cast<Scalar>();
    if (!dont_read_counts) state.counts_ = std::move(data.counts_);
}

std::vector<std::string> read_individual_ids(const std::string& filename) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    std::vector<std::string> ids = id_list::read_individual_list(input);
    input.close();
    return ids;
}

void keep_individuals(const univariate_reml_workflow::Options& options,
                      grm_merge::Samples& samples) {
    if (options.keep_file_.empty()) return;

    const std::vector<std::string> ids = read_individual_ids(options.keep_file_);
    keep_id_map(ids, samples.id_map_, samples.keep_);
    LOGGER << samples.keep_.size() << " individuals are kept from ["
           << options.keep_file_ << "]." << std::endl;
}

void remove_individuals(const univariate_reml_workflow::Options& options,
                        grm_merge::Samples& samples) {
    if (options.remove_file_.empty()) return;

    const std::vector<std::string> ids = read_individual_ids(options.remove_file_);
    const std::size_t previous = samples.keep_.size();
    remove_id_map(ids, samples.id_map_, samples.keep_);
    LOGGER << previous - samples.keep_.size() << " individuals are removed from ["
           << options.remove_file_ << "] and there are " << samples.keep_.size()
           << " individuals remaining." << std::endl;
}

// The legacy phenotype reader replaced an empty sample map with the phenotype
// rows, so an empty GRM intersection must fall back to the same order.
void adopt_phenotypes(grm_merge::Samples& samples,
                      const reml_input::Phenotypes& phenotypes) {
    if (!samples.id_map_.empty()) return;

    samples.family_ids_ = phenotypes.family_ids_;
    samples.individual_ids_ = phenotypes.individual_ids_;
    samples.keep_.resize(samples.family_ids_.size());
    samples.id_map_.clear();
    int previous = 0;
    const int num_family_ids = static_cast<int>(samples.family_ids_.size());
    for (int i = 0; i < num_family_ids; i++) {
        samples.keep_[i] = i;
        samples.id_map_.insert(std::pair<std::string, int>(
            samples.family_ids_[i] + ":" + samples.individual_ids_[i], i));
        if (previous == static_cast<int>(samples.id_map_.size())) {
            LOGGER.e(0, "Duplicate individual ID found: \"" + samples.family_ids_[i] +
                            "\t" + samples.individual_ids_[i] + "\".");
        }
        previous = samples.id_map_.size();
    }
}

template <typename Scalar>
void prune_correlated_samples(double cutoff, State<Scalar>& state) {
    LOGGER << "Pruning the GRM with a cutoff of " << cutoff << " ..." << std::endl;
    const std::vector<std::string> removed = grm_manipulation::correlated_samples(
        state.grm_, state.samples_.keep_, state.samples_.family_ids_,
        state.samples_.individual_ids_, cutoff);
    remove_id_map(removed, state.samples_.id_map_, state.samples_.keep_);
    LOGGER << "After pruning the GRM, there are " << state.samples_.keep_.size()
           << " individuals (" << removed.size() << " individuals removed)."
           << std::endl;
}

template <typename Scalar>
void update_sex(const std::string& filename, State<Scalar>& state) {
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    LOGGER << "Reading sex information from [" << filename << "]." << std::endl;
    const int updated = annotation_file::read_sex_codes(
        input, state.samples_.id_map_, state.samples_.keep_,
        static_cast<int>(state.samples_.family_ids_.size()), state.sex_, filename);
    input.close();
    LOGGER << "Sex information for " << updated
           << " individuals are update from [" << filename << "]." << std::endl;
}

template <typename Scalar>
void adjust_grm(double factor, State<Scalar>& state) {
    LOGGER << "Adjusting the GRM for sampling errors ..." << std::endl;
    grm_manipulation::adjust(state.grm_, state.counts_, state.samples_.keep_, factor);
}

template <typename Scalar>
void dosage_compensate(int mode, State<Scalar>& state) {
    LOGGER << "Parameterizing the GRM under the assumption of ";
    if (mode == 1) LOGGER << "full dosage compensation ..." << std::endl;
    else if (mode == 0) LOGGER << "no dosage compensation ..." << std::endl;
    grm_manipulation::dosage_compensate(state.grm_, state.samples_.keep_, state.sex_,
                                        mode);
}

template <typename Scalar>
void run_impl(const univariate_reml_workflow::Options& options) {
    const bool single_grm = !options.multi_grm_ && !options.grm_file_.empty();
    const bool quantitative_covariate = !options.quantitative_covariate_file_.empty();
    const bool discrete_covariate = !options.covariate_file_.empty();
    const bool quantitative_environment =
        !options.quantitative_environment_file_.empty();
    const bool categorical_environment = !options.environment_file_.empty();
    const bool adjust_grm_counts = options.adjustment_factor_ > -1.0;

    State<Scalar> state;
    std::vector<std::string> grm_files;

    if (single_grm) {
        read_grm(options, options.grm_file_, true, !adjust_grm_counts, state);
        keep_id_map(state.grm_ids_, state.samples_.id_map_, state.samples_.keep_);
        grm_files.push_back(options.grm_file_);
    } else if (options.multi_grm_) {
        grm_files = grm_merge::read_file_list(options.grm_file_, false);
        for (const std::string& grm_file : grm_files) {
            read_grm_ids(grm_file, false, state);
            keep_id_map(state.grm_ids_, state.samples_.id_map_, state.samples_.keep_);
        }
    }

    const reml_input::Phenotypes phenotypes = reml_input::read_phenotypes(
        options.phenotype_file_, options.selected_trait_);
    adopt_phenotypes(state.samples_, phenotypes);
    keep_id_map(phenotypes.rows_.ids_, state.samples_.id_map_, state.samples_.keep_);

    reml_input::Rows quantitative_covariates;
    int quantitative_covariate_count = 0;
    if (quantitative_covariate) {
        quantitative_covariate_count = reml_input::read_covariates(
            options.quantitative_covariate_file_, quantitative_covariates, true);
        keep_id_map(quantitative_covariates.ids_, state.samples_.id_map_,
                    state.samples_.keep_);
    }

    reml_input::Rows discrete_covariates;
    int discrete_covariate_count = 0;
    if (discrete_covariate) {
        discrete_covariate_count = reml_input::read_covariates(
            options.covariate_file_, discrete_covariates, false);
        keep_id_map(discrete_covariates.ids_, state.samples_.id_map_,
                    state.samples_.keep_);
    }

    reml_input::Rows quantitative_environments;
    int quantitative_environment_count = 0;
    if (quantitative_environment) {
        quantitative_environment_count = reml_input::read_environmental_factors(
            options.quantitative_environment_file_, quantitative_environments, true);
        keep_id_map(quantitative_environments.ids_, state.samples_.id_map_,
                    state.samples_.keep_);
    }

    reml_input::Rows categorical_environments;
    int categorical_environment_count = 0;
    if (categorical_environment) {
        categorical_environment_count = reml_input::read_environmental_factors(
            options.environment_file_, categorical_environments, false);
        keep_id_map(categorical_environments.ids_, state.samples_.id_map_,
                    state.samples_.keep_);
    }

    reml_input::Weights weight_data;
    if (!options.weight_file_.empty()) {
        weight_data = reml_input::read_weights(options.weight_file_);
        keep_id_map(weight_data.ids_, state.samples_.id_map_, state.samples_.keep_);
    }

    if (!options.association_only_) {
        keep_individuals(options, state.samples_);
        remove_individuals(options, state.samples_);
    }

    if (single_grm) {
        if (options.cutoff_ > -1.0) prune_correlated_samples(options.cutoff_, state);
        if (!options.sex_file_.empty()) update_sex(options.sex_file_, state);
        if (adjust_grm_counts) adjust_grm(options.adjustment_factor_, state);
        if (options.dosage_compensation_ > -1) {
            dosage_compensate(options.dosage_compensation_, state);
        }
        state.counts_.resize(0, 0);
    }

    reml_sample_layout::Layout<Scalar> layout =
        reml_sample_layout::align_phenotype<Scalar>(
            state.samples_.family_ids_, state.samples_.individual_ids_,
            state.samples_.keep_, phenotypes.rows_.ids_, phenotypes.rows_.values_,
            options.selected_trait_);
    const auto sample_count = static_cast<int>(state.samples_.keep_.size());
    if (sample_count < 1) LOGGER.e(0, "no individual is in common among the input files.");
    std::vector<std::string> common_ids = std::move(layout.ids_);
    std::map<std::string, int> common_id_rows = std::move(layout.id_rows_);
    Vector<Scalar> phenotype = std::move(layout.phenotype_);

    double case_proportion = 0.0;
    const bool case_control =
        reml_case_control::classify(phenotype, false, case_proportion);
    LOGGER << std::endl;
    if (case_control) {
        if (!options.association_only_ && options.prevalence_ < -1.0) {
            LOGGER << "Note: you can specify the disease prevalence by the option --prevalence so that GCTA can transform the variance explained to the underlying liability scale." << std::endl;
        }
    }

    int pos = 0;
    std::vector<int> drop = options.reduced_component_drop_;
    std::vector<int> component_indices;
    std::vector<int> reduced_component_indices;
    std::vector<Matrix<Scalar>> components;

    if (single_grm) {
        component_indices = reml_environment::component_indices(
            1, quantitative_environment_count, categorical_environment_count);
        if (!options.no_likelihood_ratio_test_) {
            reduced_component_indices =
                reml_reduced_model::select_components(component_indices, drop);
        }
        components.resize(component_indices.size());
        std::vector<int> kp;
        if (options.association_only_) lookup_indices(common_ids, state.grm_ids_, kp);
        else kp = state.samples_.keep_;
        components[0] = grm_alignment::copy_matrix<Scalar>(state.grm_, kp);
        if (options.unit_diagonal_) {
            reml_diagonal::normalize_to_unit_diagonal(components[0]);
        }
        pos++;
        state.grm_.resize(0, 0);
    } else if (options.multi_grm_) {
        if (!options.sex_file_.empty()) update_sex(options.sex_file_, state);
        component_indices = reml_environment::component_indices(
            static_cast<int>(grm_files.size()), quantitative_environment_count,
            categorical_environment_count);
        if (!options.no_likelihood_ratio_test_) {
            reduced_component_indices =
                reml_reduced_model::select_components(component_indices, drop);
        }
        components.resize(component_indices.size());
        LOGGER << "There are " << grm_files.size()
               << " GRM file names specified in the file [" << options.grm_file_
               << "]." << std::endl;
        std::vector<int> kp;
        const int num_grm_files = static_cast<int>(grm_files.size());
        for (int i = 0; i < num_grm_files; i++, pos++) {
            LOGGER << "Reading the GRM from the " << i + 1 << "th file ..."
                   << std::endl;
            read_grm(options, grm_files[i], true, !adjust_grm_counts, state);
            if (adjust_grm_counts) adjust_grm(options.adjustment_factor_, state);
            if (options.dosage_compensation_ > -1) {
                dosage_compensate(options.dosage_compensation_, state);
            }
            lookup_indices(common_ids, state.grm_ids_, kp);
            components[pos] = grm_alignment::align_matrix<Scalar>(state.grm_, kp);
            if (options.unit_diagonal_) {
                reml_diagonal::normalize_to_unit_diagonal(components[pos]);
            }
        }
        state.counts_.resize(0, 0);
        state.grm_.resize(0, 0);
    } else {
        component_indices.push_back(0);
        components.resize(1);
    }

    const int residual_index = static_cast<int>(component_indices.size()) - 1;
    components[residual_index] = Matrix<Scalar>::Identity(sample_count, sample_count);
    if (!options.weight_file_.empty()) {
        reml_residual::apply_weights(components[residual_index], common_id_rows,
                                     weight_data.ids_, weight_data.values_);
    }

    reml_environment::Factors<Scalar> environment =
        reml_environment::align_factors<Scalar>(
            sample_count, common_id_rows, quantitative_environment,
            quantitative_environment_count, quantitative_environments.ids_,
            quantitative_environments.values_, categorical_environment,
            categorical_environment_count, categorical_environments.ids_,
            categorical_environments.values_);
    reml_environment::append_interactions<Scalar>(
        components, static_cast<int>(grm_files.size()), environment);

    reml_design::Design<Scalar> design = reml_design::construct_design<Scalar>(
        sample_count, common_id_rows, quantitative_covariate,
        quantitative_covariate_count, quantitative_covariates.ids_,
        quantitative_covariates.values_, discrete_covariate,
        discrete_covariate_count, discrete_covariates.ids_,
        discrete_covariates.values_, environment.categorical_,
        environment.quantitative_);

    std::vector<std::string> variable_names;
    std::vector<std::string> heritability_names;
    reml_component_names::append_univariate(
        variable_names, heritability_names, static_cast<int>(grm_files.size()),
        quantitative_environment_count, categorical_environment_count);

    LOGGER << sample_count << " individuals are in common in these files."
           << std::endl;

    reml_analysis::Components<Scalar> sparse_components;
    if (options.within_family_) {
        within_family_reml::sparsify(
            components, sparse_components, component_indices, sample_count);
        components.clear();
    }

    Matrix<Scalar> inverse_v;
    Matrix<Scalar> projection;
    if (options.bending_) {
        reml_bending::bend_components(
            components, component_indices, options.inversion_.diagonal_multiplier_,
            inverse_v, projection);
    }

    double phenotypic_variance = 0.0;
    int method = options.reml_method_;
    bool information_not_invertible = false;
    int v_inverse_method = 0;
    reml_analysis::Components<Scalar> original_components_sparse;
    std::vector<std::vector<int>> component_layout;
    std::vector<std::vector<int>> previous_layout;
    std::vector<double> fixed_correlation_values;
    Vector<Scalar> fixed_effects;

    const reml_analysis::Input<Scalar> input{
        components, component_indices, reduced_component_indices, design.matrix_,
        phenotype, variable_names, heritability_names, sample_count,
        phenotypic_variance, 0.0, options.prior_proportions_, options.prior_variances_,
        false, options.within_family_, false, false, options.max_iterations_,
        options.fixed_variance_, options.force_converge_, options.no_converge_,
        options.allow_constrained_run_, options.inversion_, inverse_v, projection,
        method, information_not_invertible, v_inverse_method, sparse_components,
        original_components_sparse, component_layout, previous_layout,
        fixed_correlation_values, options.predict_random_effects_,
        options.estimate_fixed_effects_, options.estimate_fixed_effect_variance_,
        options.no_constraint_, options.no_likelihood_ratio_test_, options.association_only_,
        options.association_only_ ? false : options.cross_validation_, fixed_effects,
        reml_report::CaseControl{case_control, case_proportion, options.prevalence_},
        reml_report::CaseControl{false, 0.0, -2.0},
        state.samples_.family_ids_, state.samples_.individual_ids_, state.samples_.keep_,
        options.output_prefix_};
    reml_analysis::run(input);
}

} // namespace

void univariate_reml_workflow::run(const Options& options) {
#ifdef SINGLE_PRECISION
    run_impl<float>(options);
#else
    run_impl<double>(options);
#endif
}
