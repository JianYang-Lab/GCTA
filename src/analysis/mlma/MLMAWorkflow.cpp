#include "analysis/mlma/MLMAWorkflow.h"

#include "analysis/grm/GRMAlignment.h"
#include "analysis/mlma/MLMA.h"
#include "analysis/mlma/MLMALOCO.h"
#include "analysis/reml/REMLAnalysis.h"
#include "analysis/reml/REMLComponentNames.h"
#include "analysis/reml/REMLDesign.h"
#include "analysis/reml/REMLEnvironment.h"
#include "analysis/reml/REMLInput.h"
#include "analysis/reml/REMLReport.h"
#include "analysis/reml/REMLSampleLayout.h"
#include "analysis/reml/WithinFamilyREML.h"

#include "data/individual/GenotypeData.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <cstddef>
#include <fstream>
#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {
using Scalar = EigenMatrix::Scalar;
}

MLMAWorkflow::MLMAWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void MLMAWorkflow::run() {
    within_family_ = options_.within_family_;
    grm_bin_flag_ = options_.input_binary_;

    const bool quantitative_covariate = !options_.quantitative_covariate_file_.empty();
    const bool discrete_covariate = !options_.covariate_file_.empty();
    bool no_adjust_covariates = options_.no_adjust_covariates_;
    if (!quantitative_covariate && !discrete_covariate) no_adjust_covariates = false;

    bool grm_flag = !options_.grm_file_.empty();
    if (options_.multi_grm_) grm_flag = false;
    const bool subtract_grm_flag = !options_.subtract_grm_file_.empty();
    if (subtract_grm_flag && options_.multi_grm_) {
        LOGGER.e(0, "the --subtract-grm option cannot be used in combination with the --mgrm option.");
    }

    int quantitative_covariate_count = 0;
    int discrete_covariate_count = 0;
    std::vector<std::string> phenotype_ids;
    std::vector<std::vector<std::string>> phenotype_values;
    std::vector<std::string> quantitative_covariate_ids;
    std::vector<std::vector<std::string>> quantitative_covariates;
    std::vector<std::string> discrete_covariate_ids;
    std::vector<std::vector<std::string>> discrete_covariates;
    std::vector<std::string> grm_ids;
    std::vector<std::string> grm_files;

    if (options_.phenotype_file_.empty()) {
        LOGGER.e(0, "no file name in --pheno.");
    }
    reml_input::Phenotypes phenotypes = reml_input::read_phenotypes(
        options_.phenotype_file_, options_.selected_trait_);
    phenotype_ids = std::move(phenotypes.rows_.ids_);
    phenotype_values = std::move(phenotypes.rows_.values_);
    if (id_map_.empty()) {
        fid_ = std::move(phenotypes.family_ids_);
        pid_ = std::move(phenotypes.individual_ids_);
        indi_num_ = fid_.size();
        init_keep();
    }
    update_id_map_kp(phenotype_ids, id_map_, keep_);
    if (quantitative_covariate) {
        reml_input::Rows rows;
        quantitative_covariate_count = reml_input::read_covariates(
            options_.quantitative_covariate_file_, rows, true);
        quantitative_covariate_ids = std::move(rows.ids_);
        quantitative_covariates = std::move(rows.values_);
        update_id_map_kp(quantitative_covariate_ids, id_map_, keep_);
    }
    if (discrete_covariate) {
        reml_input::Rows rows;
        discrete_covariate_count = reml_input::read_covariates(
            options_.covariate_file_, rows, false);
        discrete_covariate_ids = std::move(rows.ids_);
        discrete_covariates = std::move(rows.values_);
        update_id_map_kp(discrete_covariate_ids, id_map_, keep_);
    }
    // The GRM reads below will overwrite keep_.
    if (keep_.size() < 1) {
        LOGGER.e(0, "no individual is in common among the input files.");
    }

    if (subtract_grm_flag) {
        grm_files.push_back(options_.grm_file_);
        grm_files.push_back(options_.subtract_grm_file_);
        for (const std::string& grm_file : grm_files) {
            read_grm(grm_file, grm_ids, false, true, true);
            update_id_map_kp(grm_ids, id_map_, keep_);
        }
    } else {
        if (grm_flag) {
            grm_files.push_back(options_.grm_file_);
            read_grm(options_.grm_file_, grm_ids, true, false, true);
            update_id_map_kp(grm_ids, id_map_, keep_);
        } else if (options_.multi_grm_) {
            read_grm_filenames(options_.grm_file_, grm_files, false);
            for (const std::string& grm_file : grm_files) {
                read_grm(grm_file, grm_ids, false, true, true);
                update_id_map_kp(grm_ids, id_map_, keep_);
            }
        } else {
            grm_files.emplace_back("NA");
            make_grm_mkl(options_.inbred_);
            for (int index : keep_) {
                grm_ids.push_back(fid_[index] + ":" + pid_[index]);
            }
        }
    }

    reml_sample_layout::SampleMap sample_map =
        reml_sample_layout::make_sample_map(fid_, pid_, keep_);
    std::vector<std::string> common_ids = std::move(sample_map.ids_);
    std::map<std::string, int> common_id_rows = std::move(sample_map.id_rows_);
    const auto sample_count = static_cast<int>(keep_.size());
    if (sample_count < 1) LOGGER.e(0, "no individual is in common in the input files.");
    LOGGER << sample_count << " individuals are in common in these files." << std::endl;

    EigenVector phenotype = reml_sample_layout::fill_phenotype<Scalar>(
        common_id_rows, sample_count, phenotype_ids, phenotype_values, options_.selected_trait_);

    std::vector<int> component_indices;
    std::vector<EigenMatrix> components;
    std::vector<int> kp;
    if (subtract_grm_flag) {
        component_indices = reml_environment::component_indices(1, 0, 0);
        components.resize(component_indices.size());

        LOGGER << "\nReading the primary GRM from [" << grm_files[1] << "] ..." << std::endl;
        read_grm(grm_files[1], grm_ids, true, false, false);
        lookup_indices(common_ids, grm_ids, kp);
        mlma::AlignedGrm<Scalar> aligned = mlma::align_grm<Scalar>(grm_, grm_n_, kp);
        components[0] = std::move(aligned.values_);
        Eigen::MatrixXf base_counts = std::move(aligned.counts_);

        LOGGER << "\nReading the secondary GRM from [" << grm_files[0] << "] ..." << std::endl;
        read_grm(grm_files[0], grm_ids, true, false, false);
        LOGGER << "\nSubtracting [" << grm_files[1] << "] from [" << grm_files[0] << "] ..." << std::endl;
        lookup_indices(common_ids, grm_ids, kp);
        mlma::subtract_grm<Scalar>(components[0], base_counts, grm_, grm_n_, kp);
        grm_.resize(0, 0);
        grm_n_.resize(0, 0);
    } else {
        component_indices = reml_environment::component_indices(
            static_cast<int>(grm_files.size()), 0, 0);
        components.resize(component_indices.size());
        if (grm_flag) {
            lookup_indices(common_ids, grm_ids, kp);
            components[0] = grm_alignment::copy_matrix<Scalar>(grm_, kp);
            grm_.resize(0, 0);
        } else if (options_.multi_grm_) {
            LOGGER << "There are " << grm_files.size()
                   << " GRM file names specified in the file [" << options_.grm_file_ << "]." << std::endl;
            for (std::size_t i = 0; i < grm_files.size(); i++) {
                LOGGER << "Reading the GRM from the " << i + 1 << "th file ..." << std::endl;
                read_grm(grm_files[i], grm_ids, true, false, true);
                lookup_indices(common_ids, grm_ids, kp);
                components[i] = grm_alignment::align_matrix<Scalar>(grm_, kp);
            }
        } else {
            lookup_indices(common_ids, grm_ids, kp);
            components[0] = mlma::copy_flat_grm<Scalar>(grm_mkl_, sample_count, kp);
            delete[] grm_mkl_;
            grm_mkl_ = nullptr;
        }
    }
    components[component_indices.size() - 1] = EigenMatrix::Identity(sample_count, sample_count);

    std::vector<EigenMatrix> environment_factors;
    EigenMatrix quantitative_environment;
    reml_design::Design<Scalar> design = reml_design::construct_design<Scalar>(
        sample_count, common_id_rows, quantitative_covariate, quantitative_covariate_count,
        quantitative_covariate_ids, quantitative_covariates, discrete_covariate,
        discrete_covariate_count, discrete_covariate_ids, discrete_covariates,
        environment_factors, quantitative_environment);
    EigenMatrix covariates = std::move(design.matrix_);
    const int covariate_count = design.column_count_;

    std::vector<std::string> variable_names;
    std::vector<std::string> heritability_names;
    reml_component_names::append_univariate(
        variable_names, heritability_names, static_cast<int>(grm_files.size()), 0, 0);

    reml_analysis::Components<Scalar> sparse_components;
    if (options_.within_family_) {
        within_family_reml::sparsify<Scalar>(
            components, sparse_components, component_indices, sample_count);
        components.clear();
    }

    LOGGER << "\nPerforming MLM association analyses"
           << (subtract_grm_flag ? "" : " (including the candidate SNP)") << " ..." << std::endl;

    double phenotypic_variance = 0.0;
    int method = options_.reml_method_;
    bool information_not_invertible = false;
    int v_inverse_method = 0;
    reml_analysis::Components<Scalar> original_components_sparse;
    std::vector<std::vector<int>> component_layout;
    std::vector<std::vector<int>> previous_layout;
    std::vector<double> fixed_correlation_values;
    EigenVector fixed_effects;
    EigenMatrix inverse_v;
    EigenMatrix projection;
    const std::vector<int> reduced_component_indices;

    const reml_analysis::Input<Scalar> input{
        components, component_indices, reduced_component_indices, covariates, phenotype,
        variable_names, heritability_names, sample_count, phenotypic_variance, 0.0,
        options_.prior_proportions_, options_.prior_variances_, false, options_.within_family_,
        false, false, options_.max_iterations_, options_.fixed_variance_,
        options_.force_converge_, options_.no_converge_, options_.allow_constrained_run_,
        options_.inversion_, inverse_v, projection, method, information_not_invertible,
        v_inverse_method, sparse_components, original_components_sparse, component_layout,
        previous_layout, fixed_correlation_values, false, true, true, options_.no_constraint_,
        true, true, false, fixed_effects, reml_report::CaseControl{false, 0.0, -2.0},
        reml_report::CaseControl{false, 0.0, -2.0}, fid_, pid_, keep_, out_};
    reml_analysis::Result<Scalar> result = reml_analysis::run(input);
    std::vector<double> variance(result.variance_.size());
    for (Eigen::Index i = 0; i < result.variance_.size(); i++) {
        variance[i] = result.variance_[i];
    }
    projection.resize(0, 0);
    components.clear();

    std::vector<float> association_phenotypes = mlma::association_phenotype<Scalar>(
        phenotype, covariates, fixed_effects, no_adjust_covariates);

    if (mu_.empty()) calcu_mu();
    const auto marker_count = static_cast<int>(include_.size());
    mlma::BlockReader read_block = [this](int start, int count) {
        std::vector<int> indices(count);
        for (int k = start, offset = 0; offset < count; k++, offset++) indices[offset] = k;
        Eigen::MatrixXf block;
        make_x_mat_subset(block, indices, false);
        return block;
    };

    EigenVector beta;
    EigenVector se;
    EigenVector pval;
    if (no_adjust_covariates) {
        mlma::Inverse inverse = [](int size, float* matrix) {
            double logdet = 0.0;
            return mlma::invert_flat_lu(size, matrix, logdet);
        };
        mlma::CovariateInput<Scalar> association_input{
            association_phenotypes.data(), inverse_v, covariates, covariate_count, sample_count, marker_count,
            read_block, inverse, options_.association_context_};
        mlma::Result<Scalar> association = mlma::run_with_covariates<Scalar>(association_input);
        beta = std::move(association.beta_);
        se = std::move(association.se_);
        pval = std::move(association.pval_);
    } else {
        mlma::Input<Scalar> association_input{
            association_phenotypes.data(), inverse_v, sample_count, marker_count, read_block,
            options_.association_context_};
        mlma::Result<Scalar> association = mlma::run<Scalar>(association_input);
        beta = std::move(association.beta_);
        se = std::move(association.se_);
        pval = std::move(association.pval_);
    }
    delete[] geno_mkl_;
    geno_mkl_ = nullptr;

    const std::string filename = out_ + ".mlma";
    LOGGER << "\nSaving the results of the mixed linear model association analyses of "
           << marker_count << " SNPs to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    mlma::write_association_header(ofile);
    for (int i = 0; i < marker_count; i++) {
        const int j = include_[i];
        mlma::AssociationRecord record{chr_[j], snp_name_[j], bp_[j], ref_a_[j],
                                       other_a_[j], 0.5 * mu_[j], beta[i], se[i], pval[i]};
        mlma::write_association_row(ofile, record);
    }
    ofile.close();
}

void MLMAWorkflow::run_loco() {
    within_family_ = false;

    const bool quantitative_covariate = !options_.quantitative_covariate_file_.empty();
    const bool discrete_covariate = !options_.covariate_file_.empty();
    bool no_adjust_covariates = options_.no_adjust_covariates_;
    if (!quantitative_covariate && !discrete_covariate) no_adjust_covariates = false;

    int quantitative_covariate_count = 0;
    int discrete_covariate_count = 0;
    std::vector<std::string> phenotype_ids;
    std::vector<std::vector<std::string>> phenotype_values;
    std::vector<std::string> quantitative_covariate_ids;
    std::vector<std::vector<std::string>> quantitative_covariates;
    std::vector<std::string> discrete_covariate_ids;
    std::vector<std::vector<std::string>> discrete_covariates;

    if (options_.phenotype_file_.empty()) {
        LOGGER.e(0, "no file name in --pheno.");
    }
    reml_input::Phenotypes phenotypes = reml_input::read_phenotypes(
        options_.phenotype_file_, options_.selected_trait_);
    phenotype_ids = std::move(phenotypes.rows_.ids_);
    phenotype_values = std::move(phenotypes.rows_.values_);
    if (id_map_.empty()) {
        fid_ = std::move(phenotypes.family_ids_);
        pid_ = std::move(phenotypes.individual_ids_);
        indi_num_ = fid_.size();
        init_keep();
    }
    update_id_map_kp(phenotype_ids, id_map_, keep_);
    if (quantitative_covariate) {
        reml_input::Rows rows;
        quantitative_covariate_count = reml_input::read_covariates(
            options_.quantitative_covariate_file_, rows, true);
        quantitative_covariate_ids = std::move(rows.ids_);
        quantitative_covariates = std::move(rows.values_);
        update_id_map_kp(quantitative_covariate_ids, id_map_, keep_);
    }
    if (discrete_covariate) {
        reml_input::Rows rows;
        discrete_covariate_count = reml_input::read_covariates(
            options_.covariate_file_, rows, false);
        discrete_covariate_ids = std::move(rows.ids_);
        discrete_covariates = std::move(rows.values_);
        update_id_map_kp(discrete_covariate_ids, id_map_, keep_);
    }
    const auto sample_count = static_cast<int>(keep_.size());
    if (sample_count < 1) LOGGER.e(0, "no individual is in common among the input files.");
    LOGGER << sample_count << " individuals are in common in these files." << std::endl;

    mlma::LocoChromosomes loco_chromosomes =
        mlma::loco_chromosomes(chr_, autosome_num_);
    if (loco_chromosomes.unique_.size() < 2) {
        LOGGER.e(0, "There is only one chromosome. The MLM leave-on-chromosome-out (LOCO) analysis requires at least two chromosomes.");
    }
    const std::vector<int> chromosomes = loco_chromosomes.autosomes_;
    const std::vector<int> original_include(include_);
    const std::map<std::string, int> original_snp_name_map(snp_name_map_);
    LOGGER << std::endl;
    if (mu_.empty()) calcu_mu();
    LOGGER << "\nCalculating the genetic relationship matrix for each of the "
           << chromosomes.size() << " chromosomes ... " << std::endl;
    mlma_loco::State state = mlma_loco::build(chromosomes, [&](int chromosome) {
        LOGGER << "Chr " << chromosome << ":" << std::endl;
        extract_chr(chromosome, chromosome);
        make_grm_mkl(options_.inbred_);

        std::vector<int> markers(include_);
        const auto marker_count = static_cast<unsigned long>(include_.size());
        include_ = original_include;
        snp_name_map_ = original_snp_name_map;
        mlma_loco::Built built{std::move(markers), marker_count,
                               std::unique_ptr<float[]>(grm_mkl_),
                               std::unique_ptr<float[]>(geno_mkl_)};
        grm_mkl_ = nullptr;
        geno_mkl_ = nullptr;
        return built;
    });

    std::vector<std::string> grm_ids;
    for (int index : keep_) {
        grm_ids.push_back(fid_[index] + ":" + pid_[index]);
    }
    reml_sample_layout::SampleMap sample_map =
        reml_sample_layout::make_sample_map(fid_, pid_, keep_);
    std::vector<std::string> common_ids = std::move(sample_map.ids_);
    std::map<std::string, int> common_id_rows = std::move(sample_map.id_rows_);

    EigenVector phenotype = reml_sample_layout::fill_phenotype<Scalar>(
        common_id_rows, sample_count, phenotype_ids, phenotype_values, options_.selected_trait_);

    std::vector<EigenMatrix> environment_factors;
    EigenMatrix quantitative_environment;
    reml_design::Design<Scalar> design = reml_design::construct_design<Scalar>(
        sample_count, common_id_rows, quantitative_covariate, quantitative_covariate_count,
        quantitative_covariate_ids, quantitative_covariates, discrete_covariate,
        discrete_covariate_count, discrete_covariate_ids, discrete_covariates,
        environment_factors, quantitative_environment);
    EigenMatrix covariates = std::move(design.matrix_);
    const int covariate_count = design.column_count_;

    std::vector<std::string> variable_names;
    std::vector<std::string> heritability_names;
    reml_component_names::append_univariate(variable_names, heritability_names, 1, 0, 0);

    LOGGER << "\nPerforming MLM association analyses (leave-one-chromosome-out) ..."
           << std::endl;

    std::vector<int> kp;
    lookup_indices(common_ids, grm_ids, kp);
    std::vector<int> component_indices(2);
    component_indices[0] = 0;
    component_indices[1] = 1;
    std::vector<EigenMatrix> components(component_indices.size());
    components[1] = EigenMatrix::Identity(sample_count, sample_count);

    double phenotypic_variance = 0.0;
    int method = options_.reml_method_;
    bool information_not_invertible = false;
    int v_inverse_method = 0;
    reml_analysis::Components<Scalar> sparse_components;
    reml_analysis::Components<Scalar> original_components_sparse;
    std::vector<std::vector<int>> component_layout;
    std::vector<std::vector<int>> previous_layout;
    std::vector<double> fixed_correlation_values;
    EigenVector fixed_effects;
    EigenMatrix inverse_v;
    EigenMatrix projection;
    const std::vector<int> reduced_component_indices;
    std::vector<double> prior_proportions = options_.prior_proportions_;
    std::vector<double> prior_variances = options_.prior_variances_;

    std::vector<mlma_loco::Evaluation<Scalar>> evaluations =
        mlma_loco::evaluate<Scalar>(std::move(state), kp, sample_count,
                                    prior_proportions, prior_variances,
                                    [&](int chromosome, mlma::Matrix<Scalar> loco_grm, float*,
                                        unsigned long chromosome_sample_count, std::vector<double>& priors,
                                        std::vector<double>& prior_vars) {
                                        LOGGER << "\n-----------------------------------\n#Chr "
                                               << chromosome << ":" << std::endl;
                                        extract_chr(chromosome, chromosome);

                                        components[0] = std::move(loco_grm);

                                        const auto current_sample_count = static_cast<int>(chromosome_sample_count);
                                        const reml_analysis::Input<Scalar> input{
                                            components, component_indices, reduced_component_indices, covariates,
                                            phenotype, variable_names, heritability_names, current_sample_count,
                                            phenotypic_variance, 0.0, priors, prior_vars, false, false, false,
                                            false, options_.max_iterations_, options_.fixed_variance_,
                                            options_.force_converge_, options_.no_converge_,
                                            options_.allow_constrained_run_, options_.inversion_, inverse_v,
                                            projection, method, information_not_invertible, v_inverse_method,
                                            sparse_components, original_components_sparse, component_layout,
                                            previous_layout, fixed_correlation_values, false, true, true,
                                            options_.no_constraint_, true, true, false, fixed_effects,
                                            reml_report::CaseControl{false, 0.0, -2.0},
                                            reml_report::CaseControl{false, 0.0, -2.0}, fid_, pid_, keep_, out_};
                                        reml_analysis::Result<Scalar> result = reml_analysis::run(input);
                                        std::vector<float> association_phenotypes = mlma::association_phenotype<Scalar>(
                                            phenotype, covariates, fixed_effects, no_adjust_covariates);
                                        priors.clear();
                                        prior_vars.resize(result.variance_.size());
                                        for (Eigen::Index i = 0; i < result.variance_.size(); i++) {
                                            prior_vars[i] = result.variance_[i];
                                        }
                                        projection.resize(0, 0);
                                        components[0].resize(0, 0);

                                        const auto marker_count = static_cast<int>(include_.size());
                                        mlma::BlockReader read_block = [this](int start, int count) {
                                            std::vector<int> indices(count);
                                            for (int k = start, offset = 0; offset < count; k++, offset++) indices[offset] = k;
                                            Eigen::MatrixXf block;
                                            make_x_mat_subset(block, indices, false);
                                            return block;
                                        };
                                        EigenVector beta;
                                        EigenVector se;
                                        EigenVector pval;
                                        if (no_adjust_covariates) {
                                            mlma::Inverse inverse = [](int size, float* matrix) {
                                                double logdet = 0.0;
                                                return mlma::invert_flat_lu(size, matrix, logdet);
                                            };
                                            mlma::CovariateInput<Scalar> association_input{
                                                association_phenotypes.data(), inverse_v, covariates, covariate_count,
                                                current_sample_count, marker_count, read_block, inverse,
                                                options_.association_context_};
                                            mlma::Result<Scalar> association =
                                                mlma::run_with_covariates<Scalar>(association_input);
                                            beta = std::move(association.beta_);
                                            se = std::move(association.se_);
                                            pval = std::move(association.pval_);
                                        } else {
                                            mlma::Input<Scalar> association_input{
                                                association_phenotypes.data(), inverse_v, current_sample_count, marker_count, read_block,
                                                options_.association_context_};
                                            mlma::Result<Scalar> association = mlma::run<Scalar>(association_input);
                                            beta = std::move(association.beta_);
                                            se = std::move(association.se_);
                                            pval = std::move(association.pval_);
                                        }

                                        include_ = original_include;
                                        snp_name_map_ = original_snp_name_map;
                                        LOGGER << "-----------------------------------" << std::endl;
                                        return mlma::Result<Scalar>{
                                            std::move(beta), std::move(se), std::move(pval)};
                                    });

    const std::string filename = out_ + ".loco.mlma";
    LOGGER << "\nSaving the results of the mixed linear model association analyses of "
           << include_.size() << " SNPs to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    mlma::write_association_header(ofile);
    for (const auto& evaluation : evaluations) {
        for (std::size_t i = 0; i < evaluation.markers_.size(); i++) {
            const int j = evaluation.markers_[i];
            mlma::AssociationRecord record{chr_[j], snp_name_[j], bp_[j], ref_a_[j],
                                           other_a_[j], 0.5 * mu_[j], evaluation.association_.beta_[i],
                                           evaluation.association_.se_[i], evaluation.association_.pval_[i]};
            mlma::write_association_row(ofile, record);
        }
    }
    ofile.close();
}
