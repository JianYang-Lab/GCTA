#include "analysis/reml/REMLConstraints.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <iostream>
#include <type_traits>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool checkDifferent(double actual, double alternative, double margin, const char* message) {
    if (std::abs(actual - alternative) > margin) return true;
    std::cerr << message << ": " << actual << " is too close to " << alternative << std::endl;
    return false;
}

template <typename Scalar>
REMLConstraints::Vector<Scalar> makeVector(const std::vector<double>& values) {
    REMLConstraints::Vector<Scalar> result(static_cast<int>(values.size()));
    for (std::size_t i = 0; i < values.size(); i++) {
        result[static_cast<int>(i)] = static_cast<Scalar>(values[i]);
    }
    return result;
}

template <typename Scalar>
bool checkVectorExact(const REMLConstraints::Vector<Scalar>& actual,
                      const REMLConstraints::Vector<Scalar>& expected,
                      const char* label) {
    if (!check(actual.size() == expected.size(), "vector dimensions differ")) return false;
    const int numValues = static_cast<int>(actual.size());
    for (int i = 0; i < numValues; i++) {
        if (!(actual[i] == expected[i])) {
            std::cerr << label << ": " << actual[i] << " != " << expected[i]
                      << " at position " << i << std::endl;
            return false;
        }
    }
    return true;
}

// Expected values below are hand-computed from the legacy algorithm and stored
// as literals. Float entries are the exact float results widened back to
// double; double entries are the exact double results. They never call the
// module under test.

template <typename Scalar>
REMLConstraints::Vector<Scalar> expectedUnivariateOneNegative() {
    if constexpr (std::is_same<Scalar, float>::value) {
        return makeVector<Scalar>({0.49333301186561584, 9.999999974752427e-07,
                                   0.0010000000474974513, 0.24333299696445465});
    } else {
        return makeVector<Scalar>({0.493333, 1e-06, 0.001, 0.243333});
    }
}

template <typename Scalar>
REMLConstraints::Vector<Scalar> expectedUnivariateMultipleNegatives() {
    if constexpr (std::is_same<Scalar, float>::value) {
        return makeVector<Scalar>({0.3799993395805359, 9.999999974752427e-07,
                                   0.004000000189989805, 9.999999974752427e-07,
                                   0.17999933660030365});
    } else {
        return makeVector<Scalar>({0.37999933333333336, 1e-06, 0.004, 1e-06,
                                   0.17999933333333334});
    }
}

template <typename Scalar>
REMLConstraints::Vector<Scalar> expectedBivariateSharedDelta() {
    if constexpr (std::is_same<Scalar, float>::value) {
        return makeVector<Scalar>({0.10999999940395355, 0.4899980127811432,
                                   0.11999999731779099, 3.999999989900971e-06,
                                   0.12999999523162842, 3.999999989900971e-06,
                                   0.0020000000949949026, 0.229993999004364});
    } else {
        return makeVector<Scalar>({0.11, 0.489998, 0.12, 4e-06, 0.13, 4e-06,
                                   0.002, 0.229994});
    }
}

template <typename Scalar>
REMLConstraints::Vector<Scalar> expectedBivariateSecondDivision() {
    if constexpr (std::is_same<Scalar, float>::value) {
        return makeVector<Scalar>({0.4000000059604645, 9.999999974752427e-07,
                                   0.04249975085258484, 0.48499950766563416,
                                   0.07000000029802322, 0.08499950170516968});
    } else {
        return makeVector<Scalar>({0.4, 1e-06, 0.04249975, 0.48499950000000003,
                                   0.07, 0.0849995});
    }
}

template <typename Scalar>
REMLConstraints::Vector<Scalar> expectedBivariateTrait2Floor() {
    if constexpr (std::is_same<Scalar, float>::value) {
        return makeVector<Scalar>({0.20000000298023224, 0.15000000596046448,
                                   3.999999989900971e-06, 0.05000000074505806,
                                   0.30000001192092896, 0.23999600112438202,
                                   0.10000000149011612});
    } else {
        return makeVector<Scalar>({0.2, 0.15, 4e-06, 0.05, 0.3, 0.239996, 0.1});
    }
}

template <typename Scalar>
REMLConstraints::Vector<Scalar> expectedBivariateLocalMarker() {
    if constexpr (std::is_same<Scalar, float>::value) {
        return makeVector<Scalar>({0.5, 9.999999974752427e-07,
                                   0.29499974846839905, 0.19499975442886353,
                                   0.23999950289726257});
    } else {
        return makeVector<Scalar>({0.5, 1e-06, 0.29499975, 0.19499975, 0.2399995});
    }
}

template <typename Scalar>
bool testUnivariateNoNegative() {
    REMLConstraints::Vector<Scalar> actual = makeVector<Scalar>({0.3, 0.0, 0.5});
    const REMLConstraints::Vector<Scalar> expected = actual;
    const int count = REMLConstraints::constrainUnivariate(actual, 1.0);
    if (!check(count == 0, "no-negative univariate count differs")) return false;
    return checkVectorExact(actual, expected, "no-negative univariate values changed");
}

template <typename Scalar>
bool testUnivariateOneNegative() {
    REMLConstraints::Vector<Scalar> actual = makeVector<Scalar>({0.5, -0.02, 0.001, 0.25});
    const int count = REMLConstraints::constrainUnivariate(actual, 1.0);
    if (!check(count == 1, "one-negative univariate count differs")) return false;
    if (!checkVectorExact(actual, expectedUnivariateOneNegative<Scalar>(),
                          "one-negative univariate values differ")) return false;
    // The floor is exactly phenotypicVariance * 1e-6, not the old value.
    if (!check(actual[1] == static_cast<Scalar>(1e-06),
               "one-negative univariate floor is not exactly 1e-6")) return false;
    return true;
}

template <typename Scalar>
bool testUnivariateMultipleNegatives() {
    REMLConstraints::Vector<Scalar> actual =
        makeVector<Scalar>({0.4, -0.05, 0.004, -0.01, 0.2});
    const int count = REMLConstraints::constrainUnivariate(actual, 1.0);
    if (!check(count == 2, "multiple-negative univariate count differs")) return false;
    if (!checkVectorExact(actual, expectedUnivariateMultipleNegatives<Scalar>(),
                          "multiple-negative univariate values differ")) return false;
    if (!check(actual[1] == static_cast<Scalar>(1e-06) && actual[3] == static_cast<Scalar>(1e-06),
               "multiple-negative univariate floors are not exactly 1e-6")) return false;
    return true;
}

template <typename Scalar>
bool testBivariateSharedDelta() {
    // Positions are non-contiguous and out of order. Trait 2 reuses local
    // index 0, so the returned count is 1 for two negative inputs.
    REMLConstraints::Vector<Scalar> actual = makeVector<Scalar>(
        {0.11, 0.5, 0.12, -0.01, 0.13, -0.02, 0.002, 0.25});
    const int count = REMLConstraints::constrainBivariate(
        actual, {5, 1, 6}, {3, 7}, 4.0);
    if (!check(count == 1, "bivariate shared-delta count differs")) return false;
    if (!checkVectorExact(actual, expectedBivariateSharedDelta<Scalar>(),
                          "bivariate shared-delta values differ")) return false;
    // Trait 2's floor uses trait 1's variance: 4 * 1e-6, not 9 * 1e-6.
    if (!check(actual[3] == static_cast<Scalar>(4e-06),
               "bivariate trait-2 floor did not use trait-1 variance")) return false;
    // Reset delta would leave 0.25 - 0.010004 = 0.239996.
    if (!checkDifferent(static_cast<double>(actual[7]), 0.239996, 1e-4,
                        "bivariate delta was reset before trait 2")) return false;
    // The two negative inputs share one marked local index.
    if (!check(count != 2, "bivariate count equals the number of negative inputs")) {
        return false;
    }
    return true;
}

template <typename Scalar>
bool testBivariateSecondDivision() {
    // Trait 1 has one negative; trait 2 has none. Delta is divided a second
    // time by trait 2's unconstrained count. Position 0 is not reduced because
    // trait 1's negative marked constrain[0] by its local index.
    REMLConstraints::Vector<Scalar> actual =
        makeVector<Scalar>({0.4, -0.03, 0.05, 0.5, 0.07, 0.1});
    const int count = REMLConstraints::constrainBivariate(actual, {1, 3, 5}, {0, 2}, 1.0);
    if (!check(count == 1, "bivariate second-division count differs")) return false;
    if (!checkVectorExact(actual, expectedBivariateSecondDivision<Scalar>(),
                          "bivariate second-division values differ")) return false;
    // Resetting delta before trait 2 would leave position 2 unchanged.
    if (!checkDifferent(static_cast<double>(actual[2]), 0.05, 1e-4,
                        "bivariate delta was reset before trait 2")) return false;
    // Skipping the second division would leave 0.05 - 0.0150005 = 0.0349995.
    if (!checkDifferent(static_cast<double>(actual[2]), 0.0349995, 1e-4,
                        "bivariate delta was not divided a second time")) return false;
    // Using the global component position as the marker would reduce position
    // 0 to 0.4 - 0.00750025 = 0.39249975.
    if (!checkDifferent(static_cast<double>(actual[0]), 0.39249975, 1e-4,
                        "local marker index did not suppress another position")) return false;
    return true;
}

template <typename Scalar>
bool testBivariateTrait2Floor() {
    // Trait 1 has no negatives; trait 2 has one. Its floor is trait 1's
    // variance times 1e-6, though trait 2's variance would be 9.0.
    REMLConstraints::Vector<Scalar> actual =
        makeVector<Scalar>({0.2, 0.15, -0.01, 0.05, 0.3, 0.25, 0.1});
    const int count = REMLConstraints::constrainBivariate(actual, {4, 0, 6}, {2, 5}, 4.0);
    if (!check(count == 1, "bivariate trait-2-floor count differs")) return false;
    if (!checkVectorExact(actual, expectedBivariateTrait2Floor<Scalar>(),
                          "bivariate trait-2-floor values differ")) return false;
    if (!check(actual[2] == static_cast<Scalar>(4e-06),
               "bivariate trait-2 floor is not 4e-6")) return false;
    if (!checkDifferent(static_cast<double>(actual[2]), 9e-06, 1e-6,
                        "bivariate trait-2 floor used trait-2 variance")) return false;
    // A 9e-6 floor would also leave 0.25 - 0.010009 = 0.239991.
    if (!checkDifferent(static_cast<double>(actual[5]), 0.239991, 1e-6,
                        "bivariate trait-2 redistribution used trait-2 variance")) return false;
    return true;
}

template <typename Scalar>
bool testBivariateLocalMarker() {
    // Within trait 1, the negative at global position 1 marks constrain[0].
    // Global position 0 is therefore skipped even though it is positive; with
    // position-based markers it would become 0.5 - 0.0100005 = 0.4899995.
    REMLConstraints::Vector<Scalar> actual =
        makeVector<Scalar>({0.5, -0.02, 0.3, 0.2, 0.25});
    const int count = REMLConstraints::constrainBivariate(actual, {1, 0, 4}, {2, 3}, 1.0);
    if (!check(count == 1, "bivariate local-marker count differs")) return false;
    if (!checkVectorExact(actual, expectedBivariateLocalMarker<Scalar>(),
                          "bivariate local-marker values differ")) return false;
    if (!checkDifferent(static_cast<double>(actual[0]), 0.4899995, 1e-4,
                        "local marker index did not suppress the same-trait position")) {
        return false;
    }
    // Resetting delta before trait 2 would leave its positives unchanged.
    if (!checkDifferent(static_cast<double>(actual[2]), 0.3, 1e-4,
                        "bivariate delta was reset before trait 2")) return false;
    return true;
}

template <typename Scalar>
bool runAll() {
    return testUnivariateNoNegative<Scalar>() &&
           testUnivariateOneNegative<Scalar>() &&
           testUnivariateMultipleNegatives<Scalar>() &&
           testBivariateSharedDelta<Scalar>() &&
           testBivariateSecondDivision<Scalar>() &&
           testBivariateTrait2Floor<Scalar>() &&
           testBivariateLocalMarker<Scalar>();
}

} // namespace

int main() {
    bool passed = true;
    if (!runAll<float>()) {
        std::cerr << "float REML constraint checks failed" << std::endl;
        passed = false;
    }
    if (!runAll<double>()) {
        std::cerr << "double REML constraint checks failed" << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
