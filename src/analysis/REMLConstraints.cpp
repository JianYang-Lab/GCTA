#include "analysis/REMLConstraints.h"

#include <vector>

namespace {

template <typename Scalar>
int constrainUnivariateImpl(REMLConstraints::Vector<Scalar>& varcmp,
                            double phenotypicVariance) {
    const double constraintScale = 1e-6;
    const double floorValue = phenotypicVariance * constraintScale;
    double delta = 0.0;
    int num = 0;
    std::vector<int> constrain(varcmp.size());

    const int componentCount = static_cast<int>(varcmp.size());
    for (int i = 0; i < componentCount; i++) {
        if (varcmp[i] < 0) {
            delta += floorValue - varcmp[i];
            varcmp[i] = floorValue;
            constrain[i] = 1;
            num++;
        }
    }
    delta /= (varcmp.size() - num);
    for (int i = 0; i < componentCount; i++) {
        if (constrain[i] < 1 && varcmp[i] > delta) varcmp[i] -= delta;
    }

    return num;
}

template <typename Scalar>
int constrainBivariateImpl(REMLConstraints::Vector<Scalar>& varcmp,
                           const std::vector<int>& trait1Positions,
                           const std::vector<int>& trait2Positions,
                           double trait1Variance) {
    const double constraintScale = 1e-6;
    const double floorValue = trait1Variance * constraintScale;
    double delta = 0.0;
    int num = 0;
    std::vector<int> constrain(varcmp.size());

    const int trait1Count = static_cast<int>(trait1Positions.size());
    for (int i = 0; i < trait1Count; i++) {
        const int pos = trait1Positions[i];
        if (varcmp[pos] < 0) {
            delta += floorValue - varcmp[pos];
            varcmp[pos] = floorValue;
            // The legacy marker is the local loop index, not the component
            // position.
            constrain[i] = 1;
            num++;
        }
    }
    delta /= (trait1Positions.size() - num);
    for (int i = 0; i < trait1Count; i++) {
        const int pos = trait1Positions[i];
        if (constrain[pos] < 1 && varcmp[pos] > delta) varcmp[pos] -= delta;
    }

    // Delta is not reset: trait 2 adds to trait 1's divided value and divides
    // the result again, even when no trait-2 component was constrained.
    num = 0;
    const int trait2Count = static_cast<int>(trait2Positions.size());
    for (int i = 0; i < trait2Count; i++) {
        const int pos = trait2Positions[i];
        if (varcmp[pos] < 0) {
            delta += floorValue - varcmp[pos];
            varcmp[pos] = floorValue;
            constrain[i] = 1;
            num++;
        }
    }
    delta /= (trait2Positions.size() - num);
    for (int i = 0; i < trait2Count; i++) {
        const int pos = trait2Positions[i];
        if (constrain[pos] < 1 && varcmp[pos] > delta) varcmp[pos] -= delta;
    }

    num = 0;
    for (int i = 0; i < static_cast<int>(constrain.size()); i++) {
        if (constrain[i] == 1) num++;
    }

    return num;
}

} // namespace

template <typename Scalar>
int REMLConstraints::constrainUnivariate(Vector<Scalar>& varcmp,
                                         double phenotypicVariance) {
    return constrainUnivariateImpl(varcmp, phenotypicVariance);
}

template <typename Scalar>
int REMLConstraints::constrainBivariate(Vector<Scalar>& varcmp,
                                        const std::vector<int>& trait1Positions,
                                        const std::vector<int>& trait2Positions,
                                        double trait1Variance) {
    return constrainBivariateImpl(varcmp, trait1Positions, trait2Positions,
                                  trait1Variance);
}

template int REMLConstraints::constrainUnivariate<float>(Vector<float>&, double);
template int REMLConstraints::constrainUnivariate<double>(Vector<double>&, double);

template int REMLConstraints::constrainBivariate<float>(Vector<float>&,
                                                        const std::vector<int>&, const std::vector<int>&, double);
template int REMLConstraints::constrainBivariate<double>(Vector<double>&,
                                                         const std::vector<int>&, const std::vector<int>&, double);
