#include "analysis/reml/REMLReducedModel.h"

#include "analysis/reml/REMLInitialization.h"
#include "analysis/reml/REMLOptimizer.h"

#include "infra/Logger.h"

#include <algorithm>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

std::vector<int> reml_reduced_model::select_components(
    const std::vector<int>& full_indices, std::vector<int>& drop) {
    std::vector<int> reduced = full_indices;
    std::stable_sort(drop.begin(), drop.end());
    drop.erase(std::unique(drop.begin(), drop.end()), drop.end());
    const int num_dropped = static_cast<int>(drop.size());
    for (int i = num_dropped - 1; i >= 0; i--) {
        if (drop[i] < 1 || drop[i] > static_cast<int>(full_indices.size()) - 1) {
            std::stringstream errmsg;
            errmsg << "there " << (full_indices.size() > 2 ? "are" : "is")
                   << " only " << full_indices.size() - 1
                   << " genetic variance component in the model. You can't drop the "
                   << drop[i] << "-th component.";
            LOGGER.e(0, errmsg.str());
        }
        reduced.erase(reduced.begin() + drop[i] - 1);
    }
    if (full_indices.size() == reduced.size()) {
        LOGGER.e(0, "no component has been dropped from the model. Please check the --reml-lrt option.");
    }
    return reduced;
}

template <typename Scalar>
reml_reduced_model::Result reml_reduced_model::evaluate(
    const Input<Scalar>& input, const reml_optimizer::UnivariateOptions& options,
    Matrix<Scalar>& inverse_v, Matrix<Scalar>& projection) {
    Result result;
    result.method_ = options.method_;
    result.information_not_invertible_ = options.information_not_invertible_;
    if (input.component_indices_.size() == 1) return result;

    const bool multi_component =
        input.component_indices_.size() - input.reduced_component_indices_.size() > 1;
    LOGGER << "\nCalculating the logLikelihood for the reduced model ...\n(variance component"
           << (multi_component ? "s " : " ");
    const int num_components = static_cast<int>(input.component_indices_.size());
    for (int i = 0; i < num_components - 1; i++) {
        const int component = input.component_indices_[i];
        if (std::find(input.reduced_component_indices_.begin(),
                      input.reduced_component_indices_.end(), component) == input.reduced_component_indices_.end()) {
            LOGGER << component + 1 << " ";
        }
    }
    LOGGER << (multi_component ? "are" : "is") << " dropped from the model)" << std::endl;

    reml_initialization::Layout layout;
    layout.component_count_ = static_cast<int>(input.reduced_component_indices_.size());
    layout.trait1_.resize(layout.component_count_);
    for (int i = 0; i < layout.component_count_; i++) layout.trait1_[i] = i;

    Vector<Scalar> variance;
    reml_initialization::initialize(std::vector<double>(), std::vector<double>(),
                                    input.phenotypic_variance_, 0.0, layout, variance);

    const auto sample_count = static_cast<int>(input.phenotype_.size());
    const auto covariate_count = static_cast<int>(input.covariates_.cols());
    Matrix<Scalar> inverse_vx(sample_count, covariate_count);
    Matrix<Scalar> inverse_xt_vx(covariate_count, covariate_count);
    Matrix<Scalar> information(layout.component_count_, layout.component_count_);
    Vector<Scalar> py(sample_count);

    const reml_optimizer::UnivariateInput<Scalar> driver_input{
        input.components_, input.reduced_component_indices_, input.covariates_,
        input.phenotype_, input.variable_names_, input.phenotypic_variance_, false,
        input.no_constraint_};
    const reml_optimizer::UnivariateResult driver_result =
        reml_optimizer::run_univariate(driver_input, options, inverse_v, projection,
                                       inverse_vx, inverse_xt_vx, information, py, variance);
    result.log_likelihood_ = driver_result.log_likelihood_;
    result.method_ = driver_result.method_;
    result.information_not_invertible_ = driver_result.information_not_invertible_;
    return result;
}

template reml_reduced_model::Result reml_reduced_model::evaluate<float>(
    const Input<float>&, const reml_optimizer::UnivariateOptions&, Matrix<float>&,
    Matrix<float>&);
template reml_reduced_model::Result reml_reduced_model::evaluate<double>(
    const Input<double>&, const reml_optimizer::UnivariateOptions&, Matrix<double>&,
    Matrix<double>&);
