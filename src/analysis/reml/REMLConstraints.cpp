#include "analysis/reml/REMLConstraints.h"

#include <vector>

namespace {

template <typename Scalar>
int constrain_univariate_impl(reml_constraints::Vector<Scalar>& varcmp,
                              double phenotypic_variance) {
    const double constraint_scale = 1e-6;
    const double floor_value = phenotypic_variance * constraint_scale;
    double delta = 0.0;
    int num = 0;
    std::vector<int> constrain(varcmp.size());

    const auto component_count = static_cast<int>(varcmp.size());
    for (int i = 0; i < component_count; i++) {
        if (varcmp[i] < 0) {
            delta += floor_value - varcmp[i];
            varcmp[i] = floor_value;
            constrain[i] = 1;
            num++;
        }
    }
    delta /= (varcmp.size() - num);
    for (int i = 0; i < component_count; i++) {
        if (constrain[i] < 1 && varcmp[i] > delta) varcmp[i] -= delta;
    }

    return num;
}

template <typename Scalar>
int constrain_bivariate_impl(reml_constraints::Vector<Scalar>& varcmp,
                             const std::vector<int>& trait1_positions,
                             const std::vector<int>& trait2_positions,
                             double trait1_variance) {
    const double constraint_scale = 1e-6;
    const double floor_value = trait1_variance * constraint_scale;
    double delta = 0.0;
    int num = 0;
    std::vector<int> constrain(varcmp.size());

    const auto trait1_count = static_cast<int>(trait1_positions.size());
    for (int i = 0; i < trait1_count; i++) {
        const int pos = trait1_positions[i];
        if (varcmp[pos] < 0) {
            delta += floor_value - varcmp[pos];
            varcmp[pos] = floor_value;
            // The legacy marker is the local loop index, not the component
            // position.
            constrain[i] = 1;
            num++;
        }
    }
    delta /= (trait1_positions.size() - num);
    for (int i = 0; i < trait1_count; i++) {
        const int pos = trait1_positions[i];
        if (constrain[pos] < 1 && varcmp[pos] > delta) varcmp[pos] -= delta;
    }

    // Delta is not reset: trait 2 adds to trait 1's divided value and divides
    // the result again, even when no trait-2 component was constrained.
    num = 0;
    const auto trait2_count = static_cast<int>(trait2_positions.size());
    for (int i = 0; i < trait2_count; i++) {
        const int pos = trait2_positions[i];
        if (varcmp[pos] < 0) {
            delta += floor_value - varcmp[pos];
            varcmp[pos] = floor_value;
            constrain[i] = 1;
            num++;
        }
    }
    delta /= (trait2_positions.size() - num);
    for (int i = 0; i < trait2_count; i++) {
        const int pos = trait2_positions[i];
        if (constrain[pos] < 1 && varcmp[pos] > delta) varcmp[pos] -= delta;
    }

    num = 0;
    for (int value : constrain) {
        if (value == 1) num++;
    }

    return num;
}

} // namespace

template <typename Scalar>
int reml_constraints::constrain_univariate(Vector<Scalar>& varcmp,
                                           double phenotypic_variance) {
    return constrain_univariate_impl(varcmp, phenotypic_variance);
}

template <typename Scalar>
int reml_constraints::constrain_bivariate(Vector<Scalar>& varcmp,
                                          const std::vector<int>& trait1_positions,
                                          const std::vector<int>& trait2_positions,
                                          double trait1_variance) {
    return constrain_bivariate_impl(varcmp, trait1_positions, trait2_positions,
                                    trait1_variance);
}

template int reml_constraints::constrain_univariate<float>(Vector<float>&, double);
template int reml_constraints::constrain_univariate<double>(Vector<double>&, double);

template int reml_constraints::constrain_bivariate<float>(Vector<float>&,
                                                          const std::vector<int>&, const std::vector<int>&, double);
template int reml_constraints::constrain_bivariate<double>(Vector<double>&,
                                                           const std::vector<int>&, const std::vector<int>&, double);
