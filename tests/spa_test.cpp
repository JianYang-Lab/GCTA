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
    constexpr double observedStatistic = 0.5;
    constexpr double qinv = -0.5;

    SPARes fast_result{0.0, 1.0, 0.0, false};
    SPA fast(mu, observedStatistic, qinv, geno, sparse);
    fast.saddleProb(&fast_result);
    SPARes dense_result{0.0, 1.0, 0.0, false};
    SPA full(mu, observedStatistic, qinv, geno, dense);
    full.saddleProb(&dense_result);
    if (!check(fast_result.bConverge && dense_result.bConverge, "SPA did not converge") ||
        !check(close(fast_result.adjustedPvalue, dense_result.adjustedPvalue), "fast and dense SPA results differ")) return 1;

    const Eigen::VectorXd other_mu = Eigen::VectorXd::Constant(4, 0.25);
    SPARes other_result{0.0, 1.0, 0.0, false};
    SPA other(other_mu, observedStatistic, qinv, geno, dense);
    other.saddleProb(&other_result);
    SPARes repeated{0.0, 1.0, 0.0, false};
    full.saddleProb(&repeated);
    if (!check(close(repeated.adjustedPvalue, dense_result.adjustedPvalue), "SPA instances share mutable state")) return 1;

    SPARes fallback{dense_result.adjustedPvalue, 1e300, 0.0, true};
    full.saddleProb(&fallback);
    if (!check(fallback.adjustedPvalue == fallback.pval && !fallback.bConverge, "SPA fallback did not preserve p")) {
        std::cerr << "fallback p_adj=" << fallback.adjustedPvalue << " p=" << fallback.pval
                  << " bConverge=" << fallback.bConverge << std::endl;
        return 1;
    }
    return 0;
}
