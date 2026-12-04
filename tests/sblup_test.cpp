#include "analysis/cojo/SBLUP.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected) {
    return std::abs(actual - expected) < 2e-5 * std::max(1.0, std::abs(expected));
}

template <typename Scalar>
bool test_precision() {
    sblup::Vector<Scalar> genotype_variance(2), nd(2), reference_genotype_variance(2), reported_sample_size(2), beta(2);
    genotype_variance << 1.0, 4.0;
    nd << 10.0, 20.0;
    reference_genotype_variance << 1.0, 1.0;
    reported_sample_size << 10.0, 10.0;
    beta << 1.0, 2.0;
    const std::vector<int> include{0, 1};
    const std::vector<int> chromosomes{1, 1};
    int read_count = 0;
    const sblup::StandardizedReader<Scalar> reader = [&read_count](int index) {
        read_count++;
        sblup::Vector<Scalar> values(4);
        values.setConstant(index == 0 ? 1.0 : 0.5);
        return values;
    };
    const std::vector<int> near_positions{1000, 1001};
    const sblup::Input<Scalar> input{
        genotype_variance,
        nd,
        reference_genotype_variance,
        reported_sample_size,
        beta,
        include,
        chromosomes,
        near_positions,
        4,
        100,
        1.0,
        reader,
    };
    const sblup::Vector<Scalar> joint = sblup::estimate(input);
    if (!check(joint.size() == 2, "SBLUP result size differs") ||
        !check(close(joint[0], -290.0 / 21.0) && close(joint[1], 340.0 / 21.0),
               "SBLUP joint estimates differ") ||
        !check(read_count == 3, "SBLUP standardized read count differs")) return false;

    read_count = 0;
    const std::vector<int> far_positions{1000, 10000};
    const sblup::Input<Scalar> separated{
        genotype_variance,
        nd,
        reference_genotype_variance,
        reported_sample_size,
        beta,
        include,
        chromosomes,
        far_positions,
        4,
        100,
        1.0,
        reader,
    };
    const sblup::Vector<Scalar> diagonal = sblup::estimate(separated);
    return check(close(diagonal[0], 10.0 / 11.0) && close(diagonal[1], 40.0 / 11.0),
                 "SBLUP window-excluded estimates differ") &&
           check(read_count == 2, "SBLUP window-excluded read count differs");
}

} // namespace

int main() {
    return test_precision<float>() && test_precision<double>() ? 0 : 1;
}
