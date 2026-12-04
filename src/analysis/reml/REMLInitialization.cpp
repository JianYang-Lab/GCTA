#include "analysis/reml/REMLInitialization.h"

#include "infra/Logger.h"

#include <cmath>
#include <cstddef>
#include <vector>

namespace {

template <typename Scalar>
void initialize_impl(const std::vector<double>& prior_variances,
                     const std::vector<double>& prior_proportions,
                     double trait1_variance,
                     double trait2_variance,
                     const reml_initialization::Layout& layout,
                     reml_initialization::Vector<Scalar>& varcmp) {
    varcmp = reml_initialization::Vector<Scalar>::Zero(layout.component_count_);

    if (!layout.trait2_.empty()) {
        if (!prior_variances.empty()) {
            // Bivariate absolute priors supply every component, including both
            // residuals and both covariances.
            for (int i = 0; i < layout.component_count_; i++) {
                varcmp[i] = static_cast<Scalar>(prior_variances[i]);
            }
        } else if (!prior_proportions.empty()) {
            double prior_sum = 0.0;
            for (std::size_t i = 0; i + 1 < layout.trait1_.size(); i++) {
                const int pos = layout.trait1_[i];
                varcmp[pos] = static_cast<Scalar>(prior_proportions[pos] * trait1_variance);
                prior_sum += prior_proportions[pos];
            }
            if (prior_sum > 1.0) {
                LOGGER.e(0, "\n  --reml-priors. The sum of all prior values for trait 1 should not exceed 1.0.");
            }
            varcmp[layout.trait1_.back()] = static_cast<Scalar>((1.0 - prior_sum) * trait1_variance);

            prior_sum = 0.0;
            for (std::size_t i = 0; i + 1 < layout.trait2_.size(); i++) {
                const int pos = layout.trait2_[i];
                // Trait 2 proportions are still scaled by trait 1's variance.
                varcmp[pos] = static_cast<Scalar>(prior_proportions[pos] * trait1_variance);
                prior_sum += prior_proportions[pos];
            }
            if (prior_sum > 1.0) {
                LOGGER.e(0, "\n  --reml-priors. The sum of all prior values for trait 2 should not exceed 1.0.");
            }
            varcmp[layout.trait2_.back()] = static_cast<Scalar>((1.0 - prior_sum) * trait2_variance);

            const double covariance_scale = std::sqrt(trait1_variance * trait2_variance);
            for (int pos : layout.covariance_) {
                varcmp[pos] = static_cast<Scalar>(prior_proportions[pos] * covariance_scale);
            }
        } else {
            for (int pos : layout.trait1_) {
                varcmp[pos] = static_cast<Scalar>(trait1_variance / layout.trait1_.size());
            }
            for (int pos : layout.trait2_) {
                varcmp[pos] = static_cast<Scalar>(trait2_variance / layout.trait2_.size());
            }
            for (std::size_t i = 0; i < layout.covariance_.size(); i++) {
                const int pos = layout.covariance_[i];
                // Scalar product and Scalar sqrt; only the 0.5 multiply
                // promotes to double, exactly as the legacy expression did.
                varcmp[pos] = static_cast<Scalar>(0.5 * std::sqrt(
                                                            varcmp[layout.trait1_[i]] * varcmp[layout.trait2_[i]]));
            }
        }
        return;
    }

    if (!prior_variances.empty()) {
        for (int i = 0; i + 1 < layout.component_count_; i++) {
            varcmp[i] = static_cast<Scalar>(prior_variances[i]);
        }
        if (prior_variances.size() < static_cast<std::size_t>(layout.component_count_)) {
            varcmp[layout.component_count_ - 1] = static_cast<Scalar>(
                trait1_variance - static_cast<double>(varcmp.sum()));
        } else {
            varcmp[layout.component_count_ - 1] =
                static_cast<Scalar>(prior_variances[layout.component_count_ - 1]);
        }
    } else if (!prior_proportions.empty()) {
        double prior_sum = 0.0;
        for (int i = 0; i + 1 < layout.component_count_; i++) {
            varcmp[i] = static_cast<Scalar>(prior_proportions[i] * trait1_variance);
            prior_sum += prior_proportions[i];
        }
        if (prior_sum > 1.0) {
            LOGGER.e(0, "\n  --reml-priors. The sum of all prior values should not exceed 1.0.");
        }
        varcmp[layout.component_count_ - 1] = static_cast<Scalar>((1.0 - prior_sum) * trait1_variance);
    } else {
        varcmp.setConstant(static_cast<Scalar>(trait1_variance / layout.component_count_));
    }
}

} // namespace

template <typename Scalar>
void reml_initialization::initialize(const std::vector<double>& prior_variances,
                                     const std::vector<double>& prior_proportions,
                                     double trait1_variance,
                                     double trait2_variance,
                                     const Layout& layout,
                                     Vector<Scalar>& varcmp) {
    initialize_impl(prior_variances, prior_proportions, trait1_variance, trait2_variance,
                    layout, varcmp);
}

template void reml_initialization::initialize<float>(const std::vector<double>&,
                                                     const std::vector<double>&, double, double, const reml_initialization::Layout&,
                                                     reml_initialization::Vector<float>&);
template void reml_initialization::initialize<double>(const std::vector<double>&,
                                                      const std::vector<double>&, double, double, const reml_initialization::Layout&,
                                                      reml_initialization::Vector<double>&);
