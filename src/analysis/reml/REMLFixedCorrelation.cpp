#include "analysis/reml/REMLFixedCorrelation.h"

#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLOptimizer.h"

#include "infra/Logger.h"

#include <cmath>
#include <ostream>
#include <vector>

template <typename Scalar>
reml_fixed_correlation::Result reml_fixed_correlation::evaluate(
    const Input<Scalar>& input, const reml_optimizer::UnivariateOptions& options,
    Matrix<Scalar>& inverse_v, Matrix<Scalar>& projection) {
    const int maximum_fixed_values =
        static_cast<int>(input.layout_.trait1_.size()) - 1;
    if (static_cast<int>(input.fixed_correlation_values_.size()) > maximum_fixed_values) {
        input.fixed_correlation_values_.resize(maximum_fixed_values);
    }

    LOGGER << "\nCalculating the logLikelihood for the model with the genetic correlation"
           << (input.fixed_correlation_values_.size() > 1 ? "s" : "")
           << " being fixed at ";
    const int num_fixed_values = static_cast<int>(input.fixed_correlation_values_.size());
    for (int i = 0; i < num_fixed_values - 1; i++) {
        LOGGER << input.fixed_correlation_values_[i] << "\t";
    }
    LOGGER << input.fixed_correlation_values_[input.fixed_correlation_values_.size() - 1]
           << std::endl;

    bivariate_reml::CorrelationLayout reduced_layout(input.layout_);
    std::vector<int> reduced_component_indices(input.component_indices_);
    const int num_trait1_positions = static_cast<int>(input.layout_.trait1_.size());
    const int num_trait2_positions = static_cast<int>(input.layout_.trait2_.size());
    for (int i = num_fixed_values - 1; i >= 0; i--) {
        for (int j = i + 1; j < num_trait1_positions; j++) {
            reduced_layout.trait1_[j]--;
        }
        for (int j = i + 1; j < num_trait2_positions; j++) {
            reduced_layout.trait2_[j]--;
        }
        // The full layout keeps every trait position, but covariance entries
        // already removed by a later fixed value lie past the shrunk vector and
        // cannot affect the reduced model.
        const int num_covariances = static_cast<int>(reduced_layout.covariance_.size());
        for (int j = i + 1; j < num_covariances; j++) {
            reduced_layout.covariance_[j]--;
        }
        reduced_component_indices.erase(reduced_component_indices.begin() + reduced_layout.covariance_[i]);
        reduced_layout.covariance_.erase(reduced_layout.covariance_.begin() + i);
    }

    Vector<Scalar> variance(reduced_component_indices.size());
    for (std::size_t i = 0; i < reduced_component_indices.size(); i++) {
        variance[i] = std::fabs(input.previous_variance_[reduced_component_indices[i]]);
        if (variance[i] < 1.0e-30) variance[i] = 0.1;
    }

    const auto sample_count = static_cast<int>(input.phenotype_.size());
    const auto covariate_count = static_cast<int>(input.covariates_.cols());
    Matrix<Scalar> inverse_vx(sample_count, covariate_count);
    Matrix<Scalar> inverse_xt_vx(covariate_count, covariate_count);
    Matrix<Scalar> information(reduced_component_indices.size(),
                               reduced_component_indices.size());
    Vector<Scalar> py(sample_count);

    const reml_optimizer::BivariateInput<Scalar> driver_input{
        input.components_, reduced_component_indices, reduced_layout, input.covariates_,
        input.phenotype_, input.variable_names_, input.phenotypic_variance_, false,
        input.no_constraint_, input.ignore_residual_covariance_,
        input.no_correlation_constraint_, true, input.layout_,
        input.fixed_correlation_values_, input.original_components_, input.v_inverse_method_};
    const reml_optimizer::UnivariateResult driver_result = reml_optimizer::run_bivariate(
        driver_input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information,
        py, variance);

    Result result;
    result.log_likelihood_ = driver_result.log_likelihood_;
    result.method_ = driver_result.method_;
    result.information_not_invertible_ = driver_result.information_not_invertible_;
    return result;
}

template reml_fixed_correlation::Result reml_fixed_correlation::evaluate<float>(
    const Input<float>&, const reml_optimizer::UnivariateOptions&, Matrix<float>&,
    Matrix<float>&);
template reml_fixed_correlation::Result reml_fixed_correlation::evaluate<double>(
    const Input<double>&, const reml_optimizer::UnivariateOptions&, Matrix<double>&,
    Matrix<double>&);
