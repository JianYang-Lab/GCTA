#ifndef REML_INITIALIZATION_H
#define REML_INITIALIZATION_H

#include <Eigen/Dense>

#include <vector>

namespace REMLInitialization {
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    // Variance components are grouped by trait in analysis order. Univariate
    // layouts put every component in trait1 and leave trait2 and covariance
    // empty. In both layouts the last trait1/trait2 position is the residual
    // component, and covariance positions are paired with trait1/trait2 by
    // index.
    struct Layout {
        int componentCount = 0;
        std::vector<int> trait1;
        std::vector<int> trait2;
        std::vector<int> covariance;
    };

    // Absolute prior variances take precedence over proportional priors, which
    // take precedence over the equal-variance default.
    template<typename Scalar>
    void initialize(const std::vector<double> &priorVariances,
                    const std::vector<double> &priorProportions,
                    double trait1Variance,
                    double trait2Variance,
                    const Layout &layout,
                    Vector<Scalar> &varcmp);

    extern template void initialize<float>(const std::vector<double> &,
        const std::vector<double> &, double, double, const Layout &, Vector<float> &);
    extern template void initialize<double>(const std::vector<double> &,
        const std::vector<double> &, double, double, const Layout &, Vector<double> &);
}

#endif
