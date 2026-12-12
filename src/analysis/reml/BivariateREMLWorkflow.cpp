#include "analysis/reml/BivariateREMLWorkflow.h"

#include "analysis/reml/BivariateREML.h"
#include "analysis/grm/DenseGRM.h"
#include "analysis/grm/GRMManipulation.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/reml/REMLAnalysis.h"
#include "analysis/reml/REMLCaseControl.h"
#include "analysis/reml/REMLComponentNames.h"
#include "analysis/reml/REMLDesign.h"
#include "analysis/reml/REMLInput.h"
#include "analysis/reml/REMLReport.h"
#include "analysis/reml/REMLSampleLayout.h"

#include "data/individual/IdMap.h"
#include "data/individual/formats/AnnotationFile.h"
#include "data/individual/formats/IdList.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <cstddef>
#include <fstream>
#include <map>
#include <optional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

template <typename Scalar>
using Matrix = bivariate_reml::Matrix<Scalar>;
template <typename Scalar>
using Vector = bivariate_reml::Vector<Scalar>;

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
// the bivariate fit cleared the counts once the single-GRM steps were done.
template <typename Scalar>
void read_grm_ids(const std::string& grm_file, bool out_id_log, State<Scalar>& state) {
    const bool initialize = state.samples_.id_map_.empty();
    grm_merge::IdFile ids = grm_merge::read_ids(grm_file, out_id_log, state.samples_);
    if (initialize) state.sex_.resize(state.samples_.family_ids_.size());
    state.grm_ids_ = std::move(ids.ids_);
}

template <typename Scalar>
void read_grm(const bivariate_reml_workflow::Options& options,
              const std::string& grm_file, bool out_id_log, bool dont_read_counts,
              State<Scalar>& state) {
    read_grm_ids(grm_file, out_id_log, state);
    dense_grm::MatrixData data = dense_grm::read(
        grm_file, static_cast<int>(state.grm_ids_.size()), options.input_binary_,
        dont_read_counts, false);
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

void keep_individuals(const bivariate_reml_workflow::Options& options,
                      grm_merge::Samples& samples) {
    if (options.keep_file_.empty()) return;

    const std::vector<std::string> ids = read_individual_ids(options.keep_file_);
    keep_id_map(ids, samples.id_map_, samples.keep_);
    LOGGER << samples.keep_.size() << " individuals are kept from ["
           << options.keep_file_ << "]." << std::endl;
}

void remove_individuals(const bivariate_reml_workflow::Options& options,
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
void run_impl(const bivariate_reml_workflow::Options& options) {
    const bool single_grm = !options.multi_grm_ && !options.grm_file_.empty();
    const bool quantitative_covariate = !options.quantitative_covariate_file_.empty();
    const bool discrete_covariate = !options.covariate_file_.empty();
    const bool adjust_grm_counts = options.adjustment_factor_ > -1.0;

    State<Scalar> state;
    std::vector<std::string> grm_files;

    if (single_grm) {
        read_grm(options, options.grm_file_, true, !adjust_grm_counts, state);
        keep_id_map(state.grm_ids_, state.samples_.id_map_, state.samples_.keep_);
        grm_files.push_back(options.grm_file_);
    } else if (options.multi_grm_) {
        grm_files = grm_merge::read_file_list(options.grm_file_, false);
        int last_sample_count = 0;
        const int num_grm_files = static_cast<int>(grm_files.size());
        for (int i = 0; i < num_grm_files; i++) {
            read_grm_ids(grm_files[i], false, state);
            if (i > 0 && static_cast<int>(state.grm_ids_.size()) != last_sample_count) {
                LOGGER.e(0, "bivariate REML can't handle multiple GRMs with different sample sizes. \n"
                            "Please use GRMs in same samples");
            }
            last_sample_count = static_cast<int>(state.grm_ids_.size());
            keep_id_map(state.grm_ids_, state.samples_.id_map_, state.samples_.keep_);
        }
    }

    const reml_input::Phenotypes phenotypes = reml_input::read_phenotypes(
        options.phenotype_file_, options.selected_trait_,
        std::optional<int>(options.second_trait_));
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

    keep_individuals(options, state.samples_);
    remove_individuals(options, state.samples_);

    if (single_grm) {
        if (options.cutoff_ > -1.0) prune_correlated_samples(options.cutoff_, state);
        if (!options.sex_file_.empty()) update_sex(options.sex_file_, state);
        if (adjust_grm_counts) adjust_grm(options.adjustment_factor_, state);
        if (options.dosage_compensation_ > -1) {
            dosage_compensate(options.dosage_compensation_, state);
        }
        state.counts_.resize(0, 0);
    }

    reml_sample_layout::SampleMap sample_map = reml_sample_layout::make_sample_map(
        state.samples_.family_ids_, state.samples_.individual_ids_, state.samples_.keep_);
    std::vector<std::string> uni_ids = std::move(sample_map.ids_);
    std::map<std::string, int> uni_id_map = std::move(sample_map.id_rows_);
    const auto keep_count = static_cast<int>(state.samples_.keep_.size());
    if (keep_count < 1) LOGGER.e(0, "no individuals are in common among the input files.");
    LOGGER.i(0, std::to_string(keep_count) + " individuals are in common in these files.");

    reml_sample_layout::BivariateLayout<Scalar> bivariate =
        reml_sample_layout::align_bivariate<Scalar>(
            uni_id_map, keep_count, phenotypes.rows_.ids_, phenotypes.rows_.values_,
            options.selected_trait_, options.second_trait_,
            options.ignore_residual_covariance_);
    if (bivariate.n1_ != static_cast<int>(bivariate.nms1_.size()) ||
        bivariate.n2_ != static_cast<int>(bivariate.nms2_.size())) {
        LOGGER.e(0, "bivariate REML cannot handle duplicate or conflicting phenotype records for the same FID:IID; each sample must have at most one record.");
    }
    const int n1 = bivariate.n1_;
    const int n2 = bivariate.n2_;
    std::vector<int> nms1 = std::move(bivariate.nms1_);
    std::vector<int> nms2 = std::move(bivariate.nms2_);
    const int sample_count = n1 + n2;
    Vector<Scalar> phenotype = std::move(bivariate.phenotype_);
    double phenotypic_variance = bivariate.y_ssq_;
    const double second_phenotypic_variance = bivariate.y2_ssq_;
    const bool ignore_residual_covariance = bivariate.ignore_ce_;

    double case_proportion1 = 0.0;
    double case_proportion2 = 0.0;
    double prevalence1 = options.prevalence_;
    double prevalence2 = options.second_prevalence_;
    const Vector<Scalar> trait1 = phenotype.segment(0, n1);
    const Vector<Scalar> trait2 = phenotype.segment(n1, n2);
    const bool case_control1 =
        reml_case_control::classify(trait1, true, case_proportion1);
    if (case_control1) LOGGER << "for trait #1" << std::endl;
    else prevalence1 = -1.0;
    const bool case_control2 =
        reml_case_control::classify(trait2, true, case_proportion2);
    if (case_control2) LOGGER << "for trait #2" << std::endl;
    else prevalence2 = -1.0;
    if ((case_control1 && prevalence1 < -1) || (case_control2 && prevalence2 < -1)) {
        LOGGER << "Note: we can specify the disease prevalence by the option --prevalence so that GCTA can transform the variance explained to the underlying liability scale." << std::endl;
    }

    int pos = 0;
    std::vector<std::vector<int>> bivariate_positions(3);
    bivariate_reml::ComponentPlan plan;
    std::vector<int> component_indices;
    bivariate_reml::Components<Scalar> components;

    if (single_grm) {
        plan = bivariate_reml::make_component_plan(
            1, n1, n2, ignore_residual_covariance);
        component_indices = plan.component_indices_;
        bivariate_reml::reserve_components(components, plan);

        bivariate_positions[0].push_back(plan.correlation_.trait1_[0]);
        bivariate_positions[1].push_back(plan.correlation_.trait2_[0]);
        bivariate_positions[2].push_back(plan.correlation_.covariance_[0]);
        bivariate_reml::fill_genetic_components(
            state.grm_, state.samples_.keep_, state.samples_.keep_, nms1, nms2, n1,
            n2, components, pos);
        pos += 3;

        state.grm_.resize(0, 0);
    } else if (options.multi_grm_) {
        if (!options.sex_file_.empty()) update_sex(options.sex_file_, state);
        plan = bivariate_reml::make_component_plan(
            static_cast<int>(grm_files.size()), n1, n2,
            ignore_residual_covariance);
        component_indices = plan.component_indices_;
        bivariate_reml::reserve_components(components, plan);

        LOGGER << "There are " << grm_files.size()
               << " GRM file names specified in the file [" + options.grm_file_
               << "]." << std::endl;
        std::vector<int> grm_keep;
        const int num_grm_files = static_cast<int>(grm_files.size());
        for (int k = 0; k < num_grm_files; k++) {
            LOGGER << "Reading the GRM from the " << k + 1 << "th file ..."
                   << std::endl;
            read_grm(options, grm_files[k], true, !adjust_grm_counts, state);
            if (adjust_grm_counts) adjust_grm(options.adjustment_factor_, state);
            if (options.dosage_compensation_ > -1) {
                dosage_compensate(options.dosage_compensation_, state);
            }
            lookup_indices(uni_ids, state.grm_ids_, grm_keep);

            bivariate_positions[0].push_back(plan.correlation_.trait1_[k]);
            bivariate_positions[1].push_back(plan.correlation_.trait2_[k]);
            bivariate_positions[2].push_back(plan.correlation_.covariance_[k]);
            bivariate_reml::fill_genetic_components(
                state.grm_, grm_keep, state.samples_.keep_, nms1, nms2, n1, n2,
                components, pos);
            pos += 3;
        }
        state.counts_.resize(0, 0);
        state.grm_.resize(0, 0);
    }

    bivariate_positions[0].push_back(plan.correlation_.trait1_.back());
    bivariate_positions[1].push_back(plan.correlation_.trait2_.back());
    if (!ignore_residual_covariance) {
        bivariate_positions[2].push_back(plan.correlation_.covariance_.back());
    }
    bivariate_reml::fill_residual_components(
        nms1, nms2, n1, n2, ignore_residual_covariance, components, pos);

    std::vector<Matrix<Scalar>> environmental_factors;
    Matrix<Scalar> quantitative_environment;
    LOGGER << "Constructing the covariances" << std::endl;
    reml_design::Design<Scalar> design = reml_design::construct_design<Scalar>(
        keep_count, uni_id_map, quantitative_covariate, quantitative_covariate_count,
        quantitative_covariates.ids_, quantitative_covariates.values_,
        discrete_covariate, discrete_covariate_count, discrete_covariates.ids_,
        discrete_covariates.values_, environmental_factors,
        quantitative_environment);
    Matrix<Scalar> covariates =
        bivariate_reml::stack_design(design.matrix_, nms1, nms2, n1, n2);

    std::vector<std::string> variable_names;
    std::vector<std::string> heritability_names;
    reml_component_names::append_bivariate(
        variable_names, heritability_names, static_cast<int>(grm_files.size()),
        !ignore_residual_covariance);

    std::vector<Matrix<Scalar>> dense_components;
    std::vector<int> reduced_component_indices;
    Matrix<Scalar> inverse_v;
    Matrix<Scalar> projection;
    int method = options.reml_method_;
    bool information_not_invertible = false;
    int v_inverse_method = 0;
    bivariate_reml::Components<Scalar> original_components;
    std::vector<std::vector<int>> previous_positions;
    std::vector<double> fixed_correlation_values = options.fixed_correlation_values_;
    Vector<Scalar> fixed_effects;

    const reml_analysis::Input<Scalar> input{
        dense_components, component_indices, reduced_component_indices, covariates,
        phenotype, variable_names, heritability_names, sample_count,
        phenotypic_variance, second_phenotypic_variance, options.prior_proportions_,
        options.prior_variances_, true, false, ignore_residual_covariance,
        options.no_correlation_constraint_, options.max_iterations_,
        options.fixed_variance_, options.force_converge_, options.no_converge_,
        options.allow_constrained_run_, options.inversion_, inverse_v, projection,
        method, information_not_invertible, v_inverse_method, components,
        original_components, bivariate_positions, previous_positions,
        fixed_correlation_values, options.predict_random_effects_,
        options.estimate_fixed_effects_, options.estimate_fixed_effect_variance_,
        options.no_constraint_, true, false, options.cross_validation_, fixed_effects,
        reml_report::CaseControl{case_control1, case_proportion1, prevalence1},
        reml_report::CaseControl{case_control2, case_proportion2, prevalence2},
        state.samples_.family_ids_, state.samples_.individual_ids_, state.samples_.keep_,
        options.output_prefix_};
    reml_analysis::run(input);
}

} // namespace

void bivariate_reml_workflow::run(const Options& options) {
    run_impl<double>(options);
}
