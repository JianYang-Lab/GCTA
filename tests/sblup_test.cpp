#include "analysis/cojo/SBLUP.h"

#include <Eigen/Dense>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected) {
    return std::abs(actual - expected) < 2e-5 * std::max(1.0, std::abs(expected));
}

template <typename Scalar>
bool test_layout(const std::string& name, const std::vector<int>& chromosomes,
                 const std::vector<int>& positions, int window_size) {
    const int num_marker = static_cast<int>(chromosomes.size());
    const int sample_count = 8;
    sblup::Vector<Scalar> genotype_variance(num_marker), nd(num_marker), reference_genotype_variance(num_marker);
    sblup::Vector<Scalar> reported_sample_size(num_marker), beta(num_marker);
    genotype_variance.setOnes();
    nd.setOnes();
    reference_genotype_variance.setOnes();
    reported_sample_size.setConstant(100.0);
    for (int i = 0; i < num_marker; i++) beta[i] = 0.01 * (i + 1);
    std::vector<sblup::Vector<Scalar>> standardized(num_marker);
    for (int i = 0; i < num_marker; i++) {
        standardized[i].resize(sample_count);
        for (int sample = 0; sample < sample_count; sample++) {
            standardized[i][sample] = static_cast<Scalar>((i + 1) * (sample + 3) % 13 - 6) / static_cast<Scalar>(6);
        }
    }

    // Independent dense oracle: the predicate and value formula are written
    // directly from the pair definition, not from the production window scan.
    Eigen::MatrixXd expected = Eigen::MatrixXd::Zero(num_marker, num_marker);
    Eigen::VectorXd score(num_marker);
    int expected_reads = num_marker;
    for (int i = 0; i < num_marker; i++) {
        score[i] = std::sqrt(static_cast<double>(genotype_variance[i])) * reported_sample_size[i] * beta[i];
        expected(i, i) = reported_sample_size[i] + 1.0;
        for (int j = i + 1; j < num_marker; j++) {
            if (chromosomes[i] != chromosomes[j] ||
                std::abs(positions[i] - positions[j]) >= window_size) {
                continue;
            }
            const double product = standardized[i].dot(standardized[j]) / static_cast<double>(sample_count);
            expected(i, j) = expected(j, i) =
                product * std::min(static_cast<double>(nd[i]), static_cast<double>(nd[j])) *
                std::sqrt(static_cast<double>(genotype_variance[i] * genotype_variance[j] /
                                              (reference_genotype_variance[i] * reference_genotype_variance[j])));
            expected_reads++;
        }
    }
    Eigen::LDLT<Eigen::MatrixXd> expected_solver(expected);
    if (!check(expected_solver.info() == Eigen::Success, name + ": oracle decomposition failed")) return false;
    const Eigen::VectorXd expected_joint = expected_solver.solve(score);

    const std::vector<int> include = [num_marker] {
        std::vector<int> indices(num_marker);
        for (int i = 0; i < num_marker; i++) indices[i] = i;
        return indices;
    }();
    std::atomic<int> read_count{0};
    const sblup::StandardizedReader<Scalar> reader = [&standardized, &read_count](int index) {
        read_count.fetch_add(1);
        return standardized[index];
    };
    const sblup::Input<Scalar> input{
        genotype_variance,
        nd,
        reference_genotype_variance,
        reported_sample_size,
        beta,
        include,
        chromosomes,
        positions,
        sample_count,
        window_size,
        1.0,
        reader,
    };
    const sblup::Vector<Scalar> joint = sblup::estimate(input);
    for (int i = 0; i < num_marker; i++) {
        if (!check(close(joint[i], expected_joint[i]),
                   name + ": joint estimate " + std::to_string(i) + " differs")) {
            return false;
        }
    }
    return check(read_count.load() == expected_reads, name + ": standardized read count differs");
}

template <typename Scalar>
bool test_layouts() {
    return test_layout<Scalar>("ordered near/far", {1, 1, 1, 1}, {1000, 1500, 500000, 500500}, 1000) &&
           test_layout<Scalar>("chromosome boundary and equality", {1, 1, 2, 2}, {1000, 2000, 1000, 1500}, 1000) &&
           test_layout<Scalar>("duplicate positions", {1, 1, 1}, {1000, 1000, 1000}, 1000) &&
           test_layout<Scalar>("unsorted early false", {1, 1, 1}, {1000, 200000, 1001}, 2000) &&
           test_layout<Scalar>("chromosome recurrence", {1, 2, 1}, {1000, 1000, 1001}, 2000);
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
    std::atomic<int> read_count{0};
    const sblup::StandardizedReader<Scalar> reader = [&read_count](int index) {
        read_count.fetch_add(1);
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
        !check(read_count.load() == 3, "SBLUP standardized read count differs")) return false;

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
           check(read_count.load() == 2, "SBLUP window-excluded read count differs");
}

} // namespace

int main() {
    return test_layouts<float>() && test_layouts<double>() && test_precision<float>() && test_precision<double>() ? 0 : 1;
}
