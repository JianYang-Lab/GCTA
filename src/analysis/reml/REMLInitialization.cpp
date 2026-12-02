#include "analysis/reml/REMLInitialization.h"

#include "infra/Logger.h"

#include <cmath>
#include <cstddef>
#include <vector>

namespace {

template <typename Scalar>
void initializeImpl(const std::vector<double>& priorVariances,
                    const std::vector<double>& priorProportions,
                    double trait1Variance,
                    double trait2Variance,
                    const REMLInitialization::Layout& layout,
                    REMLInitialization::Vector<Scalar>& varcmp) {
    varcmp = REMLInitialization::Vector<Scalar>::Zero(layout.componentCount);

    if (!layout.trait2.empty()) {
        if (!priorVariances.empty()) {
            // Bivariate absolute priors supply every component, including both
            // residuals and both covariances.
            for (int i = 0; i < layout.componentCount; i++) {
                varcmp[i] = static_cast<Scalar>(priorVariances[i]);
            }
        } else if (!priorProportions.empty()) {
            double prior_sum = 0.0;
            for (std::size_t i = 0; i + 1 < layout.trait1.size(); i++) {
                const int pos = layout.trait1[i];
                varcmp[pos] = static_cast<Scalar>(priorProportions[pos] * trait1Variance);
                prior_sum += priorProportions[pos];
            }
            if (prior_sum > 1.0) {
                LOGGER.e(0, "\n  --reml-priors. The sum of all prior values for trait 1 should not exceed 1.0.");
            }
            varcmp[layout.trait1.back()] = static_cast<Scalar>((1.0 - prior_sum) * trait1Variance);

            prior_sum = 0.0;
            for (std::size_t i = 0; i + 1 < layout.trait2.size(); i++) {
                const int pos = layout.trait2[i];
                // Trait 2 proportions are still scaled by trait 1's variance.
                varcmp[pos] = static_cast<Scalar>(priorProportions[pos] * trait1Variance);
                prior_sum += priorProportions[pos];
            }
            if (prior_sum > 1.0) {
                LOGGER.e(0, "\n  --reml-priors. The sum of all prior values for trait 2 should not exceed 1.0.");
            }
            varcmp[layout.trait2.back()] = static_cast<Scalar>((1.0 - prior_sum) * trait2Variance);

            const double covarianceScale = std::sqrt(trait1Variance * trait2Variance);
            for (int pos : layout.covariance) {
                varcmp[pos] = static_cast<Scalar>(priorProportions[pos] * covarianceScale);
            }
        } else {
            for (int pos : layout.trait1) {
                varcmp[pos] = static_cast<Scalar>(trait1Variance / layout.trait1.size());
            }
            for (int pos : layout.trait2) {
                varcmp[pos] = static_cast<Scalar>(trait2Variance / layout.trait2.size());
            }
            for (std::size_t i = 0; i < layout.covariance.size(); i++) {
                const int pos = layout.covariance[i];
                // Scalar product and Scalar sqrt; only the 0.5 multiply
                // promotes to double, exactly as the legacy expression did.
                varcmp[pos] = static_cast<Scalar>(0.5 * std::sqrt(
                                                            varcmp[layout.trait1[i]] * varcmp[layout.trait2[i]]));
            }
        }
        return;
    }

    if (!priorVariances.empty()) {
        for (int i = 0; i + 1 < layout.componentCount; i++) {
            varcmp[i] = static_cast<Scalar>(priorVariances[i]);
        }
        if (priorVariances.size() < static_cast<std::size_t>(layout.componentCount)) {
            varcmp[layout.componentCount - 1] = static_cast<Scalar>(
                trait1Variance - static_cast<double>(varcmp.sum()));
        } else {
            varcmp[layout.componentCount - 1] =
                static_cast<Scalar>(priorVariances[layout.componentCount - 1]);
        }
    } else if (!priorProportions.empty()) {
        double prior_sum = 0.0;
        for (int i = 0; i + 1 < layout.componentCount; i++) {
            varcmp[i] = static_cast<Scalar>(priorProportions[i] * trait1Variance);
            prior_sum += priorProportions[i];
        }
        if (prior_sum > 1.0) {
            LOGGER.e(0, "\n  --reml-priors. The sum of all prior values should not exceed 1.0.");
        }
        varcmp[layout.componentCount - 1] = static_cast<Scalar>((1.0 - prior_sum) * trait1Variance);
    } else {
        varcmp.setConstant(static_cast<Scalar>(trait1Variance / layout.componentCount));
    }
}

} // namespace

template <typename Scalar>
void REMLInitialization::initialize(const std::vector<double>& priorVariances,
                                    const std::vector<double>& priorProportions,
                                    double trait1Variance,
                                    double trait2Variance,
                                    const Layout& layout,
                                    Vector<Scalar>& varcmp) {
    initializeImpl(priorVariances, priorProportions, trait1Variance, trait2Variance,
                   layout, varcmp);
}

template void REMLInitialization::initialize<float>(const std::vector<double>&,
                                                    const std::vector<double>&, double, double, const REMLInitialization::Layout&,
                                                    REMLInitialization::Vector<float>&);
template void REMLInitialization::initialize<double>(const std::vector<double>&,
                                                     const std::vector<double>&, double, double, const REMLInitialization::Layout&,
                                                     REMLInitialization::Vector<double>&);
