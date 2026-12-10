#include "analysis/fastbat/SPA.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double first, double second, double tolerance = 1e-10) {
    return std::isfinite(first) && std::isfinite(second) && std::abs(first - second) <= tolerance;
}

} // namespace

int main() {
    const Eigen::VectorXd mu = Eigen::VectorXd::Constant(4, 0.5);
    const Eigen::VectorXd geno = (Eigen::VectorXd(4) << 0.0, 1.0, 0.0, -1.0).finished();
    const std::vector<uint32_t> sparse{0, 1};
    const std::vector<uint32_t> dense{0, 1, 2, 3};
    constexpr double OBSERVED_STATISTIC = 0.5;
    constexpr double QINV = -0.5;

    SPARes fast_result{0.0, 1.0, 0.0, false};
    SPA fast(mu, OBSERVED_STATISTIC, QINV, geno, sparse);
    fast.saddle_prob(&fast_result);
    SPARes dense_result{0.0, 1.0, 0.0, false};
    SPA full(mu, OBSERVED_STATISTIC, QINV, geno, dense);
    full.saddle_prob(&dense_result);
    if (!check(fast_result.b_converge_ && dense_result.b_converge_, "SPA did not converge") ||
        !check(close(fast_result.adjusted_pvalue_, dense_result.adjusted_pvalue_), "fast and dense SPA results differ")) return 1;

    const Eigen::VectorXd other_mu = Eigen::VectorXd::Constant(4, 0.25);
    SPARes other_result{0.0, 1.0, 0.0, false};
    SPA other(other_mu, OBSERVED_STATISTIC, QINV, geno, dense);
    other.saddle_prob(&other_result);
    SPARes repeated{0.0, 1.0, 0.0, false};
    full.saddle_prob(&repeated);
    if (!check(close(repeated.adjusted_pvalue_, dense_result.adjusted_pvalue_), "SPA instances share mutable state")) return 1;

    SPARes fallback{dense_result.adjusted_pvalue_, 1e300, 0.0, true};
    full.saddle_prob(&fallback);
    if (!check(fallback.adjusted_pvalue_ == fallback.pval_ && !fallback.b_converge_, "SPA fallback did not preserve p")) {
        std::cerr << "fallback p_adj=" << fallback.adjusted_pvalue_ << " p=" << fallback.pval_
                  << " bConverge=" << fallback.b_converge_ << std::endl;
        return 1;
    }

    // A statistic outside the genotype sum range has no root and is reported as
    // a converged fit with a zero probability, so the root search takes the
    // infinite-root branch for both the observed and the inverse statistic.
    SPARes outside{0.0, 1.0, 0.0, false};
    SPA outside_spa(mu, 2.0, -2.0, geno, dense);
    outside_spa.saddle_prob(&outside);
    if (!check(outside.b_converge_ && outside.adjusted_pvalue_ == 0.0,
               "SPA outside the genotype range did not report a converged fit")) return 1;
    return 0;
}
