// Must precede Eigen so that the norm products use the same MKL backend as the
// legacy translation units that included gcta.h.
#include "infra/numeric_backend.h"

#include "analysis/reml/REMLOptimizer.h"

#include "analysis/reml/BivariateREML.h"
#include "analysis/reml/REMLConstraints.h"
#include "analysis/reml/REMLInformation.h"
#include "analysis/reml/REMLInversion.h"
#include "analysis/reml/REMLUpdates.h"
#include "analysis/reml/WithinFamilyREML.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <ios>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

// The three legacy REML models differ only in the component storage, the V
// inversion, and the constraints.
enum class ModelKind { Univariate,
                       Bivariate,
                       WithinFamily };

// Legacy calcu_Hi: compute the Fisher information and invert it in place. The
// live flag is never cleared, and a failed inversion only warns when the
// caller asked to force convergence.
template <typename Scalar, typename ComponentVector>
void update_information(const reml_optimizer::Matrix<Scalar>& projection,
                        const ComponentVector& components,
                        const std::vector<int>& component_indices,
                        const reml_optimizer::UnivariateOptions& options,
                        reml_optimizer::Matrix<Scalar>& information,
                        bool& information_not_invertible) {
    reml_information::fisher_information(projection, components, component_indices, information);
    if (!reml_information::invert(information, options.inversion_.method_)) {
        if (options.force_converge_) {
            LOGGER << "Warning: the information matrix is not invertible." << std::endl;
            information_not_invertible = true;
        } else {
            LOGGER.e(0, "the information matrix is not invertible.");
        }
    }
}

// The legacy univariate, bivariate and within-family loops differ only in the
// component storage, the V inversion, and the constraints. All drivers share
// this iteration so that their state transitions cannot drift apart.
template <typename Scalar, ModelKind model, typename Input>
reml_optimizer::UnivariateResult run_iteration(
    const Input& input, const reml_optimizer::UnivariateOptions& options,
    reml_optimizer::Matrix<Scalar>& inverse_v, reml_optimizer::Matrix<Scalar>& projection,
    reml_optimizer::Matrix<Scalar>& inverse_vx,
    reml_optimizer::Matrix<Scalar>& inverse_xt_vx,
    reml_optimizer::Matrix<Scalar>& information, reml_optimizer::Vector<Scalar>& py,
    reml_optimizer::Vector<Scalar>& variance) {
    const std::vector<std::string> method_names = {"AI-REML", "Fisher-scoring REML", "EM-REML"};
    const std::vector<int>& component_indices = input.component_indices_;
    const reml_optimizer::Matrix<Scalar>& covariates = input.covariates_;
    const reml_optimizer::Vector<Scalar>& phenotype = input.phenotype_;
    const std::vector<std::string>& variable_names = input.variable_names_;
    const auto sample_count = static_cast<int>(phenotype.size());
    const auto component_count = static_cast<int>(component_indices.size());

    int constraint_count = 0;
    int iteration = 0;
    [[maybe_unused]] bool correlation_note_emitted = false;
    const int original_method = options.method_;
    int method = options.method_;
    double logdet = 0.0;
    double logdet_covariates = 0.0;
    double previous_log_likelihood = -1e20;
    double log_likelihood = -1e20;
    double dlog_l = 1000.0;
    reml_optimizer::Vector<Scalar> previous_previous_variance(variance);
    reml_optimizer::Vector<Scalar> previous_variance(variance);
    const reml_optimizer::Vector<Scalar> initial_variance(variance);
    bool converged = false;
    bool information_not_invertible = options.information_not_invertible_;

    for (iteration = 0; iteration < options.max_iterations_; iteration++) {
        if constexpr (model == ModelKind::Bivariate) {
            if (input.fixed_correlation_) {
                bivariate_reml::update_fixed_correlation_components(
                    previous_variance, input.layout_, input.original_layout_,
                    input.fixed_correlation_values_, input.original_components_,
                    input.components_);
            }
        }
        if (iteration == 0) {
            previous_variance = initial_variance;
            if (input.prior_variance_) {
                if (options.fixed_variance_) {
                    LOGGER << "Variance components are fixed at: " << variance.transpose() << std::endl;
                } else {
                    LOGGER << "Prior values of variance components: " << variance.transpose() << std::endl;
                }
            } else {
                method = 2;
                LOGGER << "Calculating prior values of variance components by EM-REML ..." << std::endl;
            }
        }
        if (iteration == 1) {
            method = original_method;
            LOGGER << "Running " << method_names[method] << " algorithm ..." << "\nIter.\tlogL\t";
            for (int i = 0; i < component_count; i++) {
                LOGGER << variable_names[component_indices[i]] << "\t";
            }
            LOGGER << std::endl;
        }

        // The legacy ts/tp pairs only fill the unused local timing variables, so
        // they produce output only if a matching ts is missing; keep the pairs.
        LOGGER.ts("DBGtime");
        if constexpr (model == ModelKind::Bivariate) {
            // The bivariate inversion carries its own live method state and
            // always continues, as calcu_Vi_bivar did.
            bivariate_reml::invert_v(input.components_, component_indices, sample_count,
                                     previous_variance, inverse_v, logdet,
                                     input.v_inverse_method_, options.inversion_.execution_context_);
        } else if constexpr (model == ModelKind::WithinFamily) {
            // The legacy loop ignored the within-family inversion return value.
            within_family_reml::invert(component_indices, input.components_, sample_count,
                                       previous_variance, inverse_v, logdet);
        } else {
            if (!reml_inversion::invert_v(input.components_, component_indices, sample_count,
                                          previous_variance, options.inversion_, inverse_v,
                                          logdet)) {
                LOGGER << "Warning: V matrix is not positive-definite.\n";
                variance = previous_previous_variance;
                if (!reml_inversion::invert_v(input.components_, component_indices, sample_count,
                                              variance, options.inversion_, inverse_v, logdet)) {
                    LOGGER.e(0, "V matrix is not positive-definite.");
                }
                // The legacy rollback reuses the projection from before this
                // attempt, so P is not recomputed here.
                update_information(projection, input.components_, component_indices, options,
                                   information, information_not_invertible);
                information = static_cast<Scalar>(2) * information;
                break;
            }
        }
        LOGGER.tp("DBGtime");

        LOGGER.ts("DBGtime");
        logdet_covariates = reml_inversion::invert_p(inverse_v, covariates, options.inversion_,
                                                     inverse_vx, inverse_xt_vx, projection);
        LOGGER.tp("DBGtime");

        LOGGER.ts("DBGtime");
        if (method == 0) {
            const bool inverted = reml_updates::average_information(
                projection, phenotype, input.components_, component_indices,
                previous_variance, dlog_l, options.inversion_.method_, information, py,
                variance);
            if (!inverted) {
                if (options.force_converge_) {
                    LOGGER << "Warning: the information matrix is not invertible." << std::endl;
                    information_not_invertible = true;
                } else {
                    LOGGER.e(0, "the information matrix is not invertible.");
                }
            }
        } else if (method == 1) {
            // Legacy reml_equation recomputes and inverts hi, then returns
            // without a Fisher update or hi doubling when the flag is set.
            update_information(projection, input.components_, component_indices, options,
                               information, information_not_invertible);
            if (!information_not_invertible) {
                reml_updates::fisher_scoring(projection, phenotype, input.components_,
                                             component_indices, information, py, variance);
                information = static_cast<Scalar>(2) * information;
            }
        } else if (method == 2) {
            reml_updates::expectation_maximization(
                projection, phenotype, input.components_, component_indices,
                previous_variance, sample_count, py, variance);
        }
        LOGGER.tp("DBGtime");

        log_likelihood = reml_optimizer::restricted_log_likelihood(logdet_covariates, logdet,
                                                                   static_cast<double>((phenotype.transpose() * py)(0, 0)));

        if (options.force_converge_ && information_not_invertible) break;

        if (!input.no_constraint_) {
            if constexpr (model == ModelKind::Bivariate) {
                constraint_count = reml_constraints::constrain_bivariate(
                    variance, input.layout_.trait1_, input.layout_.trait2_,
                    input.phenotypic_variance_);
            } else {
                // Univariate and within-family share the same variance
                // constraint.
                constraint_count = reml_constraints::constrain_univariate(
                    variance, input.phenotypic_variance_);
            }
        }
        if constexpr (model == ModelKind::Bivariate) {
            // The correlation constraint is independent of --reml-no-constrain;
            // --reml-bivar-no-constrain alone disables it.
            if (!input.no_correlation_constraint_) {
                bivariate_reml::constrain_correlation(
                    variance, input.layout_, input.ignore_residual_covariance_,
                    options.inversion_.diagonal_multiplier_, correlation_note_emitted);
            }
        }
        if (iteration > 0) {
            LOGGER << iteration << "\t" << std::fixed << LOGGER.setprecision(2)
                   << log_likelihood << "\t";
            for (int i = 0; i < component_count; i++) {
                LOGGER << LOGGER.setprecision(5) << variance[i] << "\t";
            }
            if (constraint_count > 0) {
                LOGGER << "(" << constraint_count << " component(s) constrained)" << std::endl;
            } else {
                LOGGER << std::endl;
            }
        } else {
            if (!input.prior_variance_) {
                LOGGER << "Updated prior values: " << variance.transpose() << std::endl;
            }
            LOGGER << "logL: " << log_likelihood << std::endl;
        }

        if (options.fixed_variance_) {
            variance = previous_variance;
            break;
        }
        if (constraint_count * 2 > component_count) {
            if (options.allow_constrained_run_) {
                LOGGER.w(0, "more than half of the variance components are constrained.");
            } else {
                LOGGER.e(0, "analysis stopped because more than half of the variance components are constrained. The result would be unreliable.\n You may have a try of the option --no-constrain.");
            }
        }
        if ((options.force_converge_ || options.no_converge_) && previous_log_likelihood > log_likelihood) {
            variance = previous_variance;
            update_information(projection, input.components_, component_indices, options,
                               information, information_not_invertible);
            information = static_cast<Scalar>(2) * information;
            break;
        }

        dlog_l = log_likelihood - previous_log_likelihood;
        if (reml_optimizer::has_converged(variance, previous_variance, dlog_l)) {
            converged = true;
            if (method == 2) {
                update_information(projection, input.components_, component_indices, options,
                                   information, information_not_invertible);
                information = static_cast<Scalar>(2) * information;
            }
            break;
        }
        previous_previous_variance = previous_variance;
        previous_variance = variance;
        previous_log_likelihood = log_likelihood;
    }

    if (options.fixed_variance_) {
        LOGGER << "Warning: the model is evaluated at fixed variance components. The (log-)likelihood might not be maximised." << std::endl;
    } else {
        if (converged) {
            LOGGER << "Log-likelihood ratio converged." << std::endl;
        } else {
            if (options.force_converge_ || options.no_converge_) {
                LOGGER << "Warning: Log-likelihood not converged. Results are not reliable." << std::endl;
            } else if (iteration == options.max_iterations_) {
                std::stringstream errmsg;
                errmsg << "Log-likelihood not converged (stop after " << options.max_iterations_
                       << " iteractions). \nYou can specify the option --maxit to allow for more iterations." << std::endl;
                if (options.max_iterations_ > 1) LOGGER.e(0, errmsg.str());
            }
        }
    }

    reml_optimizer::UnivariateResult result;
    result.log_likelihood_ = log_likelihood;
    result.method_ = method;
    result.information_not_invertible_ = information_not_invertible;
    return result;
}

} // namespace

double reml_optimizer::restricted_log_likelihood(double logdet_covariates,
                                                 double logdet_variance,
                                                 double projected_phenotype) {
    return -0.5 * (logdet_covariates + logdet_variance + projected_phenotype);
}

double reml_optimizer::nonnegative_likelihood_ratio(double full_log_likelihood,
                                                    double reduced_log_likelihood) {
    double likelihood_ratio = 2.0 * (full_log_likelihood - reduced_log_likelihood);
    if (likelihood_ratio < 0.0) likelihood_ratio = 0.0;
    return likelihood_ratio;
}

template <typename Scalar>
bool reml_optimizer::has_converged(const Vector<Scalar>& current,
                                   const Vector<Scalar>& previous,
                                   double dlog_l) {
    return (current - previous).squaredNorm() / current.squaredNorm() < 1e-8 && (std::fabs(dlog_l) < 1e-4 || (std::fabs(dlog_l) < 1e-2 && dlog_l < 0));
}

template <typename Scalar>
reml_optimizer::UnivariateResult reml_optimizer::run_univariate(
    const UnivariateInput<Scalar>& input, const UnivariateOptions& options,
    Matrix<Scalar>& inverse_v, Matrix<Scalar>& projection,
    Matrix<Scalar>& inverse_vx, Matrix<Scalar>& inverse_xt_vx,
    Matrix<Scalar>& information, Vector<Scalar>& py, Vector<Scalar>& variance) {
    return run_iteration<Scalar, ModelKind::Univariate>(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information, py,
        variance);
}

template <typename Scalar>
reml_optimizer::UnivariateResult reml_optimizer::run_bivariate(
    const BivariateInput<Scalar>& input, const UnivariateOptions& options,
    Matrix<Scalar>& inverse_v, Matrix<Scalar>& projection,
    Matrix<Scalar>& inverse_vx, Matrix<Scalar>& inverse_xt_vx,
    Matrix<Scalar>& information, Vector<Scalar>& py, Vector<Scalar>& variance) {
    return run_iteration<Scalar, ModelKind::Bivariate>(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information, py,
        variance);
}

template <typename Scalar>
reml_optimizer::UnivariateResult reml_optimizer::run_within_family(
    const WithinFamilyInput<Scalar>& input, const UnivariateOptions& options,
    Matrix<Scalar>& inverse_v, Matrix<Scalar>& projection,
    Matrix<Scalar>& inverse_vx, Matrix<Scalar>& inverse_xt_vx,
    Matrix<Scalar>& information, Vector<Scalar>& py, Vector<Scalar>& variance) {
    return run_iteration<Scalar, ModelKind::WithinFamily>(
        input, options, inverse_v, projection, inverse_vx, inverse_xt_vx, information, py,
        variance);
}

template bool reml_optimizer::has_converged<float>(const Vector<float>&,
                                                   const Vector<float>&, double);
template bool reml_optimizer::has_converged<double>(const Vector<double>&,
                                                    const Vector<double>&, double);

template reml_optimizer::UnivariateResult reml_optimizer::run_univariate<float>(
    const UnivariateInput<float>&, const UnivariateOptions&, Matrix<float>&,
    Matrix<float>&, Matrix<float>&, Matrix<float>&, Matrix<float>&,
    Vector<float>&, Vector<float>&);
template reml_optimizer::UnivariateResult reml_optimizer::run_univariate<double>(
    const UnivariateInput<double>&, const UnivariateOptions&, Matrix<double>&,
    Matrix<double>&, Matrix<double>&, Matrix<double>&, Matrix<double>&,
    Vector<double>&, Vector<double>&);

template reml_optimizer::UnivariateResult reml_optimizer::run_bivariate<float>(
    const BivariateInput<float>&, const UnivariateOptions&, Matrix<float>&,
    Matrix<float>&, Matrix<float>&, Matrix<float>&, Matrix<float>&,
    Vector<float>&, Vector<float>&);
template reml_optimizer::UnivariateResult reml_optimizer::run_bivariate<double>(
    const BivariateInput<double>&, const UnivariateOptions&, Matrix<double>&,
    Matrix<double>&, Matrix<double>&, Matrix<double>&, Matrix<double>&,
    Vector<double>&, Vector<double>&);

template reml_optimizer::UnivariateResult reml_optimizer::run_within_family<float>(
    const WithinFamilyInput<float>&, const UnivariateOptions&, Matrix<float>&,
    Matrix<float>&, Matrix<float>&, Matrix<float>&, Matrix<float>&,
    Vector<float>&, Vector<float>&);
template reml_optimizer::UnivariateResult reml_optimizer::run_within_family<double>(
    const WithinFamilyInput<double>&, const UnivariateOptions&, Matrix<double>&,
    Matrix<double>&, Matrix<double>&, Matrix<double>&, Matrix<double>&,
    Vector<double>&, Vector<double>&);
