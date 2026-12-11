#include "analysis/reml/REMLAnalysis.h"

#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLFixedCorrelation.h"
#include "analysis/reml/REMLInitialization.h"
#include "analysis/reml/REMLInversion.h"
#include "analysis/reml/REMLOptimizer.h"
#include "analysis/reml/REMLPrediction.h"
#include "analysis/reml/REMLReducedModel.h"
#include "analysis/reml/REMLReport.h"
#include "analysis/reml/REMLSummary.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <fstream>
#include <optional>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

template <typename Scalar>
reml_optimizer::UnivariateOptions make_options(
    const reml_analysis::Input<Scalar>& input) {
    reml_optimizer::UnivariateOptions options;
    options.method_ = input.method_;
    options.max_iterations_ = input.max_iterations_;
    options.fixed_variance_ = input.fixed_variance_;
    options.force_converge_ = input.force_converge_;
    options.no_converge_ = input.no_converge_;
    options.allow_constrained_run_ = input.allow_constrained_run_;
    options.information_not_invertible_ = input.information_not_invertible_;
    options.inversion_ = input.inversion_;
    return options;
}

bivariate_reml::CorrelationLayout correlation_layout(
    const std::vector<std::vector<int>>& layout) {
    bivariate_reml::CorrelationLayout result;
    if (layout.size() > 0) result.trait1_ = layout[0];
    if (layout.size() > 1) result.trait2_ = layout[1];
    if (layout.size() > 2) result.covariance_ = layout[2];
    return result;
}

} // namespace

template <typename Scalar>
reml_analysis::Result<Scalar> reml_analysis::run(const Input<Scalar>& input) {
    if (!input.bivariate_) {
        Vector<Scalar> centered = input.phenotype_.array() - input.phenotype_.mean();
        input.phenotypic_variance_ =
            centered.squaredNorm() / (input.sample_count_ - 1.0);
        if (!(std::fabs(input.phenotypic_variance_) < 1e30)) {
            LOGGER.e(0, "the phenotypic variance is infinite. Please check the missing data in your phenotype file. Missing values should be represented by \"NA\" or \"-9\".");
        }
    }

    const bool prior_proportions_given = !input.prior_proportions_.empty();
    const bool prior_variances_given = !input.prior_variances_.empty();
    const std::size_t required_priors =
        input.component_indices_.size() - (input.bivariate_ ? 0 : 1);
    if (prior_proportions_given && input.prior_proportions_.size() < required_priors) {
        std::stringstream errmsg;
        errmsg << "in option --priors. There are "
               << input.component_indices_.size() << " variance components. At least "
               << required_priors << " prior values should be specified.";
        LOGGER.e(0, errmsg.str());
    }
    if (prior_variances_given && input.prior_variances_.size() < required_priors) {
        std::stringstream errmsg;
        errmsg << "in option --priors-var. There are "
               << input.component_indices_.size() << " variance components. At least "
               << required_priors << " prior values should be specified.";
        LOGGER.e(0, errmsg.str());
    }

    LOGGER << "\nPerforming " << (input.bivariate_ ? "bivariate" : "")
           << " REML analysis ... (Note: may take hours depending on sample size)."
           << std::endl;
    if (input.sample_count_ < 10) LOGGER.e(0, "sample size is too small.");
    LOGGER << input.sample_count_ << " observations, " << input.covariates_.cols()
           << " fixed effect(s), and " << input.component_indices_.size()
           << " variance component(s)(including residual variance)." << std::endl;

    const int sample_count = input.sample_count_;
    const auto covariate_count = static_cast<int>(input.covariates_.cols());
    const auto component_count = static_cast<int>(input.component_indices_.size());
    Matrix<Scalar> inverse_vx(sample_count, covariate_count);
    Matrix<Scalar> inverse_xt_vx(covariate_count, covariate_count);
    Matrix<Scalar> information(component_count, component_count);
    Vector<Scalar> py(sample_count);
    Vector<Scalar> variance;

    reml_initialization::Layout initialization;
    initialization.component_count_ = component_count;
    if (input.bivariate_) {
        initialization.trait1_ = input.layout_[0];
        initialization.trait2_ = input.layout_[1];
        initialization.covariance_ = input.layout_[2];
    } else {
        initialization.trait1_.resize(component_count);
        for (int i = 0; i < component_count; i++) initialization.trait1_[i] = i;
    }
    reml_initialization::initialize(input.prior_variances_, input.prior_proportions_,
                                    input.phenotypic_variance_,
                                    input.second_phenotypic_variance_, initialization,
                                    variance);

    const bool prior_variance = prior_variances_given || prior_proportions_given;
    reml_optimizer::UnivariateOptions options = make_options(input);
    reml_optimizer::UnivariateResult fit;
    if (input.bivariate_) {
        const bivariate_reml::CorrelationLayout layout = correlation_layout(input.layout_);
        bivariate_reml::CorrelationLayout original_layout;
        if (!input.previous_layout_.empty()) {
            original_layout = correlation_layout(input.previous_layout_);
        }
        const reml_optimizer::BivariateInput<Scalar> driver_input{
            input.components_sparse_, input.component_indices_, layout, input.covariates_,
            input.phenotype_, input.variable_names_, input.phenotypic_variance_,
            prior_variance, input.no_constraint_, input.ignore_residual_covariance_,
            input.no_correlation_constraint_, false, original_layout,
            input.fixed_correlation_values_, input.original_components_sparse_,
            input.v_inverse_method_};
        fit = reml_optimizer::run_bivariate(driver_input, options, input.inverse_v_,
                                            input.projection_, inverse_vx, inverse_xt_vx,
                                            information, py, variance);
    } else if (input.within_family_) {
        const reml_optimizer::WithinFamilyInput<Scalar> driver_input{
            input.components_sparse_, input.component_indices_, input.covariates_,
            input.phenotype_, input.variable_names_, input.phenotypic_variance_,
            prior_variance, input.no_constraint_};
        fit = reml_optimizer::run_within_family(driver_input, options, input.inverse_v_,
                                                input.projection_, inverse_vx,
                                                inverse_xt_vx, information, py, variance);
    } else {
        const reml_optimizer::UnivariateInput<Scalar> driver_input{
            input.components_, input.component_indices_, input.covariates_,
            input.phenotype_, input.variable_names_, input.phenotypic_variance_,
            prior_variance, input.no_constraint_};
        fit = reml_optimizer::run_univariate(driver_input, options, input.inverse_v_,
                                             input.projection_, inverse_vx, inverse_xt_vx,
                                             information, py, variance);
    }
    input.method_ = fit.method_;
    input.information_not_invertible_ = fit.information_not_invertible_;
    const double log_likelihood = fit.log_likelihood_;

    Matrix<Scalar> random_effects;
    if (input.predict_random_effects_) {
        if (input.bivariate_ || input.within_family_) {
            random_effects = reml_prediction::random_effects(
                input.components_sparse_, input.component_indices_, py, variance);
        } else {
            random_effects = reml_prediction::random_effects(
                input.components_, input.component_indices_, py, variance);
        }
    }
    if (input.estimate_fixed_effects_) {
        input.fixed_effects_ = reml_prediction::fixed_effects(inverse_xt_vx, inverse_vx,
                                                              input.phenotype_);
    }

    reml_summary::VarianceLayout variance_layout;
    if (input.bivariate_) {
        variance_layout.trait1_ = input.layout_[0];
        variance_layout.trait2_ = input.layout_[1];
    } else {
        variance_layout.trait1_.resize(component_count);
        for (int i = 0; i < component_count; i++) variance_layout.trait1_[i] = i;
    }
    const reml_summary::VpEstimates phenotypic_variance =
        reml_summary::calculate_vp(variance, information, variance_layout);
    std::vector<reml_summary::Estimate> heritability(component_count - 1);
    const int num_heritability = static_cast<int>(heritability.size());
    for (int i = 0; i < num_heritability; i++) {
        heritability[i] =
            reml_summary::calculate_hsq(variance, information, variance_layout, phenotypic_variance, i);
    }

    double reduced_log_likelihood = 0.0;
    double likelihood_ratio = 0.0;
    if (!input.no_likelihood_ratio_test_) {
        reml_optimizer::UnivariateOptions reduced_options = make_options(input);
        const reml_reduced_model::Input<Scalar> reduced_input{
            input.components_, input.component_indices_, input.reduced_component_indices_,
            input.covariates_, input.phenotype_, input.variable_names_,
            input.phenotypic_variance_, input.no_constraint_};
        const reml_reduced_model::Result reduced =
            reml_reduced_model::evaluate(reduced_input, reduced_options, input.inverse_v_,
                                         input.projection_);
        input.method_ = reduced.method_;
        input.information_not_invertible_ = reduced.information_not_invertible_;
        reduced_log_likelihood = reduced.log_likelihood_;
        likelihood_ratio =
            reml_optimizer::nonnegative_likelihood_ratio(log_likelihood,
                                                         reduced_log_likelihood);
    }

    double fixed_correlation_log_likelihood = 0.0;
    if (input.bivariate_ && !input.fixed_correlation_values_.empty()) {
        reml_optimizer::UnivariateOptions fixed_options = make_options(input);
        const bivariate_reml::CorrelationLayout layout = correlation_layout(input.layout_);
        input.previous_layout_ = input.layout_;
        input.original_components_sparse_ = input.components_sparse_;
        const reml_fixed_correlation::Input<Scalar> fixed_input{
            input.fixed_correlation_values_, layout, input.component_indices_, variance,
            input.components_sparse_, input.original_components_sparse_, input.covariates_,
            input.phenotype_, input.variable_names_, input.phenotypic_variance_,
            input.no_constraint_, input.ignore_residual_covariance_,
            input.no_correlation_constraint_, input.v_inverse_method_};
        const reml_fixed_correlation::Result fixed =
            reml_fixed_correlation::evaluate(fixed_input, fixed_options, input.inverse_v_,
                                             input.projection_);
        input.method_ = fixed.method_;
        input.information_not_invertible_ = fixed.information_not_invertible_;
        fixed_correlation_log_likelihood = fixed.log_likelihood_;
        likelihood_ratio = reml_optimizer::nonnegative_likelihood_ratio(
            log_likelihood, fixed_correlation_log_likelihood);
    }

    if (input.association_only_) {
        Result<Scalar> result;
        result.variance_ = variance;
        return result;
    }

    std::optional<bivariate_reml::CorrelationLayout> bivariate_layout;
    if (input.bivariate_) bivariate_layout = correlation_layout(input.layout_);
    std::optional<reml_report::ReducedModel> reduced_model;
    if (!input.no_likelihood_ratio_test_ && component_count > 1) {
        reduced_model = reml_report::ReducedModel{
            reduced_log_likelihood,
            static_cast<std::size_t>(component_count - input.reduced_component_indices_.size())};
    }
    std::optional<reml_report::FixedCorrelationModel> fixed_correlation_model;
    if (input.bivariate_ && !input.fixed_correlation_values_.empty()) {
        fixed_correlation_model = reml_report::FixedCorrelationModel{
            fixed_correlation_log_likelihood, input.fixed_correlation_values_};
    }

    const reml_report::Input<Scalar> report{
        variance, information, input.fixed_effects_, inverse_xt_vx, variance_layout, phenotypic_variance,
        heritability, bivariate_layout, input.variable_names_, input.heritability_names_,
        input.trait1_, input.trait2_,
        !input.force_converge_ || !input.information_not_invertible_, log_likelihood,
        likelihood_ratio, reduced_model, fixed_correlation_model, input.sample_count_,
        input.estimate_fixed_effects_, input.estimate_fixed_effect_variance_,
        input.output_prefix_};
    reml_report::write(report);

    if (input.predict_random_effects_) {
        const std::string random_effect_file = input.output_prefix_ + ".indi.blp";
        reml_prediction::write_individual_effects(
            random_effect_file, input.family_ids_, input.individual_ids_, input.keep_, py,
            variance, random_effects);
    }

    if (input.cross_validation_) {
        const std::string random_effect_file = input.output_prefix_ + ".indi.cvblp";
        std::ofstream random_effect_output(random_effect_file.c_str());
        if (!random_effect_output) LOGGER.e(0, "cannot open the file [" + random_effect_file + "] to write.");
        double logdet = 0.0;
        reml_inversion::invert_v(input.components_, input.component_indices_, sample_count,
                                 variance, input.inversion_, input.inverse_v_, logdet);
        reml_inversion::invert_p(input.inverse_v_, input.covariates_, input.inversion_,
                                 inverse_vx, inverse_xt_vx, input.projection_);
        const reml_prediction::CrossValidatedBlup<Scalar> prediction =
            reml_prediction::cross_validated_blup(
                input.components_, input.component_indices_, input.inverse_v_, inverse_vx,
                inverse_xt_vx, input.covariates_, input.phenotype_, variance);
        input.fixed_effects_ = prediction.fixed_effects_;
        reml_prediction::write_cross_validated_effects(
            random_effect_output, random_effect_file, input.family_ids_,
            input.individual_ids_, input.keep_, prediction.b_blups_, prediction.cv_blups_);
    }

    Result<Scalar> result;
    result.variance_ = variance;
    return result;
}

template reml_analysis::Result<float> reml_analysis::run<float>(const Input<float>&);
template reml_analysis::Result<double> reml_analysis::run<double>(const Input<double>&);
