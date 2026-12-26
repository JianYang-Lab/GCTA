#include "analysis/grm/GRMAlignment.h"
#include "analysis/mlma/MLMA.h"

#include "linalg/ExecutionContext.hpp"
#include "backend/metal/metal_test_init.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected, double tolerance) {
    return std::abs(actual - expected) < tolerance * std::max(1.0, std::abs(expected));
}

bool invert(int size, float* matrix) {
    Eigen::MatrixXf dense(size, size);
    for (int i = 0; i < size; i++) {
        for (int j = 0; j < size; j++) dense(i, j) = matrix[i * size + j];
    }
    dense = dense.inverse();
    for (int i = 0; i < size; i++) {
        for (int j = 0; j < size; j++) matrix[i * size + j] = dense(i, j);
    }
    return true;
}

bool test_association_writer() {
    std::ostringstream output;
    mlma::write_association_header(output);
    if (!check(output.str() == "Chr\tSNP\tbp\tA1\tA2\tFreq\tb\tse\tp\n", "MLMA association header differs")) return false;

    const mlma::AssociationRecord numeric{7, "rs7", 12345, "A", "G", 0.25, 1.5, 0.125, 0.05};
    output.str("");
    mlma::write_association_row(output, numeric);
    if (!check(output.str() == "7\trs7\t12345\tA\tG\t0.25\t1.5\t0.125\t0.05\n", "MLMA numeric association row differs")) return false;

    mlma::AssociationRecord sentinel = numeric;
    sentinel.pval_ = 2.0;
    output.str("");
    mlma::write_association_row(output, sentinel);
    if (!check(output.str() == "7\trs7\t12345\tA\tG\tNA\tNA\tNA\tNA\n", "MLMA association sentinel row differs")) return false;

    mlma::AssociationRecord boundary = numeric;
    boundary.pval_ = 1.5;
    output.str("");
    mlma::write_association_row(output, boundary);
    if (!check(output.str() == "7\trs7\t12345\tA\tG\t0.25\t1.5\t0.125\t1.5\n", "MLMA association p-value boundary differs")) return false;

    const mlma::AssociationRecord field_order{22, "rsOrder", 987654, "C", "T", 0.75, -3.5, 2.25, 0.0001};
    output.str("");
    mlma::write_association_row(output, field_order);
    return check(output.str() == "22\trsOrder\t987654\tC\tT\t0.75\t-3.5\t2.25\t0.0001\n", "MLMA association field order differs");
}

bool test_loco_chromosomes() {
    const std::vector<int> marker_chromosomes{3, 1, 2, 1, 5, 2, 4, 3};
    const mlma::LocoChromosomes mixed = mlma::loco_chromosomes(marker_chromosomes, 3);
    if (!check(mixed.unique_ == std::vector<int>{1, 2, 3, 4, 5}, "MLMA LOCO chromosomes are not sorted unique") ||
        !check(mixed.autosomes_ == std::vector<int>{1, 2, 3}, "MLMA LOCO autosomes differ")) return false;

    const std::vector<int> two_unique_markers{4, 9, 4};
    const mlma::LocoChromosomes two_unique = mlma::loco_chromosomes(two_unique_markers, 4);
    if (!check(two_unique.unique_ == std::vector<int>{4, 9}, "MLMA LOCO two-chromosome unique set differs") ||
        !check(two_unique.autosomes_ == std::vector<int>{4}, "MLMA LOCO two-chromosome autosome set differs") ||
        !check(!(two_unique.unique_.size() < 2), "MLMA LOCO two-chromosome prefilter is satisfied")) return false;

    const mlma::LocoChromosomes empty = mlma::loco_chromosomes(std::vector<int>(), 22);
    return check(empty.unique_.empty(), "MLMA LOCO empty unique set differs") &&
           check(empty.autosomes_.empty(), "MLMA LOCO empty autosome set differs");
}

template <typename Scalar>
bool test_association_phenotype() {
    mlma::Vector<Scalar> phenotypes(3);
    phenotypes << 1.5, -2.0, 0.25;
    mlma::Matrix<Scalar> covariates(3, 2);
    covariates << 2.0, -1.0,
        0.5, 1.0,
        -1.5, 2.0;
    mlma::Vector<Scalar> coefficients(2);
    coefficients << 0.25, -0.5;
    const mlma::Vector<Scalar> y_copy = phenotypes;
    const mlma::Matrix<Scalar> x_copy = covariates;
    const mlma::Vector<Scalar> coefficient_copy = coefficients;

    const std::vector<float> adjusted = mlma::association_phenotype<Scalar>(phenotypes, covariates, coefficients, false);
    if (!check(adjusted.size() == 3, "MLMA association phenotype sample count differs") ||
        !check(adjusted[0] == 0.5f && adjusted[1] == -1.625f && adjusted[2] == 1.625f,
               "MLMA association phenotype covariate adjustment differs")) return false;

    // The mismatched coefficients make covariates * coefficients invalid, so this branch must not evaluate it.
    mlma::Vector<Scalar> unreachable(4);
    unreachable << std::numeric_limits<Scalar>::infinity(), std::numeric_limits<Scalar>::infinity(),
        std::numeric_limits<Scalar>::infinity(), std::numeric_limits<Scalar>::infinity();
    const mlma::Vector<Scalar> unreachable_copy = unreachable;
    const std::vector<float> unadjusted = mlma::association_phenotype<Scalar>(phenotypes, covariates, unreachable, true);
    if (!check(unadjusted.size() == 3, "MLMA unadjusted association phenotype sample count differs") ||
        !check(unadjusted[0] == 1.5f && unadjusted[1] == -2.0f && unadjusted[2] == 0.25f,
               "MLMA unadjusted association phenotype differs")) return false;

    return check((phenotypes.array() == y_copy.array()).all(), "MLMA association phenotype modified y") &&
           check((covariates.array() == x_copy.array()).all(), "MLMA association phenotype modified X") &&
           check((coefficients.array() == coefficient_copy.array()).all(),
                 "MLMA association phenotype modified coefficients") &&
           check((unreachable.array() == unreachable_copy.array()).all(),
                 "MLMA association phenotype modified unused coefficients");
}

template <typename Scalar>
bool test_loco_grm() {
    const std::vector<int> chrs{1, 2, 1, 3};
    std::vector<float> skipped(9, 20.0f);
    std::vector<float> chr2{
        1.0f,
        1.0f,
        2.0f,
        1.0f,
        2.0f,
        3.0f,
        2.0f,
        3.0f,
        4.0f,
    };
    std::vector<float> duplicate(9, 40.0f);
    std::vector<float> chr3{
        3.0f,
        5.0f,
        7.0f,
        5.0f,
        5.0f,
        11.0f,
        7.0f,
        11.0f,
        9.0f,
    };
    const std::vector<float*> grm_chrs{skipped.data(), chr2.data(), duplicate.data(), chr3.data()};
    const std::vector<float> marker_count{2.0f, 4.0f, 8.0f, 12.0f};
    const std::vector<int> kp{2, 0, 1};

    const mlma::Matrix<Scalar> actual = mlma::make_loco_grm<Scalar>(0, chrs, grm_chrs, marker_count, kp, 3);
    mlma::Matrix<Scalar> expected(3, 3);
    expected << 7.75f, 5.75f, 9.0f,
        5.75f, 2.5f, 4.0f,
        9.0f, 4.0f, 4.25f;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            if (!check(actual(i, j) == expected(i, j), "MLMA LOCO GRM differs")) return false;
        }
    }
    return true;
}

template <typename Scalar>
bool test_copy_grm() {
    mlma::Matrix<Scalar> source(4, 4);
    source << 1.0, 2.0, 3.0, 4.0,
        5.0, 6.0, 7.0, 8.0,
        9.0, 10.0, 11.0, 12.0,
        13.0, 14.0, 15.0, 16.0;
    const std::vector<int> kp{2, 0, 3, 1};

    const mlma::Matrix<Scalar> actual = grm_alignment::copy_matrix(source, kp);

    mlma::Matrix<Scalar> expected(4, 4);
    expected << 11.0, 3.0, 15.0, 7.0,
        3.0, 1.0, 13.0, 5.0,
        15.0, 13.0, 16.0, 8.0,
        7.0, 5.0, 8.0, 6.0;
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            if (!check(actual(i, j) == expected(i, j), "MLMA copied GRM differs") ||
                !check(actual(i, j) == actual(j, i), "MLMA copied GRM is not symmetric")) return false;
        }
    }
    return true;
}

template <typename Scalar>
bool test_copy_flat_grm() {
    const float source[] = {
        1.0f,
        2.0f,
        3.0f,
        4.0f,
        5.0f,
        6.0f,
        7.0f,
        8.0f,
        9.0f,
        10.0f,
        11.0f,
        12.0f,
        13.0f,
        14.0f,
        15.0f,
        16.0f,
    };
    const std::vector<int> kp{2, 0, 3, 1};

    const mlma::Matrix<Scalar> actual = mlma::copy_flat_grm<Scalar>(source, 4, kp);

    mlma::Matrix<Scalar> expected(4, 4);
    expected << 11.0, 3.0, 15.0, 7.0,
        3.0, 1.0, 13.0, 5.0,
        15.0, 13.0, 16.0, 8.0,
        7.0, 5.0, 8.0, 6.0;
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            if (!check(actual(i, j) == expected(i, j), "MLMA copied flat GRM differs") ||
                !check(actual(i, j) == actual(j, i), "MLMA copied flat GRM is not symmetric")) return false;
        }
    }
    return true;
}

template <typename Scalar>
bool test_align_grm_values() {
    mlma::Matrix<Scalar> source(4, 4);
    source << 1.0, 2.0, 3.0, 4.0,
        5.0, 6.0, 7.0, 8.0,
        9.0, 10.0, 11.0, 12.0,
        13.0, 14.0, 15.0, 16.0;
    const std::vector<int> kp{2, 0, 3, 1};

    const mlma::Matrix<Scalar> actual = grm_alignment::align_matrix(source, kp);

    mlma::Matrix<Scalar> expected(4, 4);
    expected << 11.0, 9.0, 15.0, 10.0,
        9.0, 1.0, 13.0, 5.0,
        15.0, 13.0, 16.0, 14.0,
        10.0, 5.0, 14.0, 6.0;
    for (int j = 0; j < 4; j++) {
        for (int k = 0; k < 4; k++) {
            if (!check(actual(j, k) == expected(j, k), "MLMA aligned relationship matrix differs") ||
                !check(actual(j, k) == actual(k, j), "MLMA aligned relationship matrix is not symmetric")) return false;
        }
    }
    return true;
}

template <typename Scalar>
bool test_align_grm() {
    mlma::Matrix<Scalar> source(4, 4);
    source << 1.0, 2.0, 3.0, 4.0,
        5.0, 6.0, 7.0, 8.0,
        9.0, 10.0, 11.0, 12.0,
        13.0, 14.0, 15.0, 16.0;
    Eigen::MatrixXf source_n(4, 4);
    source_n << 21.0f, 22.0f, 23.0f, 24.0f,
        25.0f, 26.0f, 27.0f, 28.0f,
        29.0f, 30.0f, 31.0f, 32.0f,
        33.0f, 34.0f, 35.0f, 36.0f;
    const std::vector<int> kp{2, 0, 3, 1};

    const mlma::AlignedGrm<Scalar> actual = mlma::align_grm(source, source_n, kp);

    mlma::Matrix<Scalar> expected_values(4, 4);
    expected_values << 11.0, 9.0, 15.0, 10.0,
        9.0, 1.0, 13.0, 5.0,
        15.0, 13.0, 16.0, 14.0,
        10.0, 5.0, 14.0, 6.0;
    Eigen::MatrixXf expected_counts(4, 4);
    expected_counts << 31.0f, 29.0f, 35.0f, 30.0f,
        29.0f, 21.0f, 33.0f, 25.0f,
        35.0f, 33.0f, 36.0f, 34.0f,
        30.0f, 25.0f, 34.0f, 26.0f;
    for (int j = 0; j < 4; j++) {
        for (int k = 0; k < 4; k++) {
            if (!check(actual.values_(j, k) == expected_values(j, k), "MLMA aligned GRM values differ") ||
                !check(actual.counts_(j, k) == expected_counts(j, k), "MLMA aligned GRM counts differ") ||
                !check(actual.values_(j, k) == actual.values_(k, j), "MLMA aligned GRM values are not symmetric") ||
                !check(actual.counts_(j, k) == actual.counts_(k, j), "MLMA aligned GRM counts are not symmetric")) return false;
        }
    }
    return true;
}

template <typename Scalar>
bool test_subtract_grm(double tolerance) {
    mlma::Matrix<Scalar> base(4, 4);
    base << 1.0, 2.0, 3.0, 4.0,
        2.0, 5.0, 6.0, 7.0,
        3.0, 6.0, 8.0, 9.0,
        4.0, 7.0, 9.0, 10.0;
    Eigen::MatrixXf base_n(4, 4);
    base_n << 10.0f, 11.0f, 12.0f, 13.0f,
        11.0f, 14.0f, 15.0f, 16.0f,
        12.0f, 15.0f, 17.0f, 18.0f,
        13.0f, 16.0f, 18.0f, 19.0f;
    mlma::Matrix<Scalar> subtract(4, 4);
    subtract << 0.5, 1.0, 1.5, 2.0,
        1.0, 2.5, 3.0, 3.5,
        1.5, 3.0, 4.0, 4.5,
        2.0, 3.5, 4.5, 5.0;
    Eigen::MatrixXf subtract_n(4, 4);
    subtract_n << 1.0f, 2.0f, 3.0f, 4.0f,
        2.0f, 3.0f, 4.0f, 5.0f,
        3.0f, 4.0f, 5.0f, 6.0f,
        4.0f, 5.0f, 6.0f, 7.0f;
    const std::vector<int> kp{2, 0, 3, 1};

    mlma::subtract_grm(base, base_n, subtract, subtract_n, kp);

    mlma::Matrix<Scalar> expected(4, 4);
    expected << -2.0, 2.1875, 1.5, 4.444444444444444,
        2.1875, 5.346153846153846, 7.454545454545454, 7.857142857142857,
        1.5, 7.454545454545454, 10.1, 11.115384615384615,
        4.444444444444444, 7.857142857142857, 11.115384615384615, 11.40625;
    for (int j = 0; j < 4; j++) {
        for (int k = 0; k < 4; k++) {
            if (!check(close(base(j, k), expected(j, k), tolerance), "MLMA weighted GRM subtraction differs") ||
                !check(base(j, k) == base(k, j), "MLMA weighted GRM subtraction is not symmetric")) return false;
        }
    }
    return true;
}

template <typename Scalar>
bool test_small(double tolerance) {
    float phenotype[] = {1.0f, 2.0f, 3.0f};
    mlma::Matrix<Scalar> inverse_variance = 2.0 * mlma::Matrix<Scalar>::Identity(3, 3);
    std::vector<std::pair<int, int>> calls;
    const mlma::BlockReader reader = [&calls](int start, int count) {
        calls.emplace_back(start, count);
        Eigen::MatrixXf block(3, 3);
        block << 1.0f, 0.0f, 0.0f,
            0.0f, 1.0f, 0.0f,
            1.0f, 1.0f, 0.0f;
        return block;
    };
    const mlma::Input<Scalar> input{phenotype, inverse_variance, 3, 3, reader};
    const mlma::Result<Scalar> result = mlma::run(input);
    if (!check(inverse_variance.rows() == 0 && inverse_variance.cols() == 0, "MLMA did not clear Vi") ||
        !check(calls == std::vector<std::pair<int, int>>{{0, 3}}, "MLMA small block calls differ") ||
        !check(close(result.beta_[0], 2.0, tolerance) && close(result.se_[0], 0.5, tolerance),
               "MLMA first unadjusted estimate differs") ||
        !check(close(result.beta_[1], 2.5, tolerance) && close(result.se_[1], 0.5, tolerance),
               "MLMA second unadjusted estimate differs") ||
        !check(result.pval_[0] >= 0.0 && result.pval_[0] <= 1.0 && result.pval_[1] >= 0.0 && result.pval_[1] <= 1.0,
               "MLMA p-values are invalid")) return false;

    mlma::Matrix<Scalar> covariance = 2.0 * mlma::Matrix<Scalar>::Identity(3, 3);
    mlma::Matrix<Scalar> fixed = mlma::Matrix<Scalar>::Ones(3, 1);
    const mlma::CovariateInput<Scalar> covariate_input{
        phenotype,
        covariance,
        fixed,
        1,
        3,
        3,
        reader,
        invert,
    };
    const mlma::Result<Scalar> adjusted = mlma::run_with_covariates(covariate_input);
    if (!check(covariance.rows() == 0 && covariance.cols() == 0, "MLMA covariate path did not clear Vi") ||
        !check(close(adjusted.beta_[0], 0.0, tolerance) && close(adjusted.se_[0], std::sqrt(0.75), tolerance),
               "MLMA first covariate-adjusted estimate differs") ||
        !check(close(adjusted.beta_[1], 1.5, tolerance) && close(adjusted.se_[1], std::sqrt(0.75), tolerance),
               "MLMA second covariate-adjusted estimate differs") ||
        !check(adjusted.pval_[0] >= 0.0 && adjusted.pval_[0] <= 1.0 &&
                   adjusted.pval_[1] >= 0.0 && adjusted.pval_[1] <= 1.0,
               "MLMA covariate-adjusted p-values are invalid")) return false;

    mlma::Matrix<Scalar> negative = -2.0 * mlma::Matrix<Scalar>::Identity(3, 3);
    const mlma::Input<Scalar> negative_input{phenotype, negative, 3, 3, reader};
    const mlma::Result<Scalar> sentinel = mlma::run(negative_input);
    return check(sentinel.pval_[0] == 2.0 && sentinel.pval_[1] == 2.0,
                 "MLMA sentinel p-values differ");
}

template <typename Scalar>
bool test_batch_blocks(double tolerance) {
    const int num_indi = 6;
    const int num_marker = 130;
    Eigen::MatrixXf block(num_indi, num_marker);
    // 130 marker columns split as 64+64+2 in the batched projection; the
    // pattern is non-uniform so a transposed or shifted batch cannot match.
    for (int marker = 0; marker < num_marker; marker++) {
        for (int sample = 0; sample < num_indi; sample++) {
            const std::uint32_t state = 1103515245u * static_cast<std::uint32_t>(marker + 1) +
                                        12345u * static_cast<std::uint32_t>(sample + 1) + 1013904223u;
            block(sample, marker) = static_cast<float>((state >> 16) % 3);
        }
        bool uniform = true;
        for (int sample = 1; sample < num_indi; sample++) {
            if (block(sample, marker) != block(0, marker)) uniform = false;
        }
        if (uniform) block(0, marker) = block(0, marker) == 2.0f ? 0.0f : block(0, marker) + 1.0f;
    }
    std::vector<std::pair<int, int>> calls;
    const mlma::BlockReader reader = [&calls, &block](int start, int count) {
        calls.emplace_back(start, count);
        return block;
    };

    std::vector<float> phenotype_values{0.5f, -1.5f, 2.0f, 0.25f, -0.75f, 1.25f};
    Eigen::VectorXd phenotype(num_indi);
    for (int sample = 0; sample < num_indi; sample++) phenotype[sample] = phenotype_values[sample];
    // A full but deliberately asymmetric inverse-variance matrix pins the Vi^T
    // view: treating it as symmetric would shift every estimate beyond
    // tolerance.
    mlma::Matrix<Scalar> inverse_variance(num_indi, num_indi);
    Eigen::MatrixXd inverse_variance_values(num_indi, num_indi);
    for (int row = 0; row < num_indi; row++) {
        for (int column = 0; column < num_indi; column++) {
            const double value =
                (row == column ? 4.0 : 0.0) + 0.1 * (row + 1) * 0.1 * (num_indi - column);
            inverse_variance(row, column) = static_cast<Scalar>(value);
            inverse_variance_values(row, column) = value;
        }
    }
    std::vector<double> expected_beta(num_marker);
    std::vector<double> expected_se(num_marker);
    for (int marker = 0; marker < num_marker; marker++) {
        Eigen::VectorXd genotypes(num_indi);
        for (int sample = 0; sample < num_indi; sample++) genotypes[sample] = block(sample, marker);
        const Eigen::VectorXd projected = inverse_variance_values * genotypes;
        const double precision = genotypes.dot(projected);
        expected_beta[marker] = phenotype.dot(projected) / precision;
        expected_se[marker] = std::sqrt(1.0 / precision);
    }

    mlma::Matrix<Scalar> unadjusted_variance = inverse_variance;
    const mlma::Input<Scalar> input{
        phenotype_values.data(), unadjusted_variance, num_indi, num_marker, reader};
    const mlma::Result<Scalar> result = mlma::run(input);
    if (!check(calls == std::vector<std::pair<int, int>>{{0, num_marker}},
               "MLMA batch block calls differ") ||
        !check(unadjusted_variance.rows() == 0 && unadjusted_variance.cols() == 0,
               "MLMA batch run did not clear Vi")) return false;
    for (int marker = 0; marker < num_marker; marker++) {
        if (!check(close(result.beta_[marker], expected_beta[marker], tolerance),
                   "MLMA batch estimate differs") ||
            !check(close(result.se_[marker], expected_se[marker], tolerance),
                   "MLMA batch standard error differs") ||
            !check(result.pval_[marker] >= 0.0 && result.pval_[marker] <= 1.0,
                   "MLMA batch p-value is invalid")) return false;
    }

    const int covariate_count = 3;
    mlma::Matrix<Scalar> fixed_effects(num_indi, covariate_count);
    Eigen::MatrixXd covariates(num_indi, covariate_count);
    for (int sample = 0; sample < num_indi; sample++) {
        const double values[covariate_count] = {
            1.0,
            sample - 2.5,
            static_cast<double>((sample * 2 + 1) % 3) - 1.0,
        };
        for (int column = 0; column < covariate_count; column++) {
            fixed_effects(sample, column) = static_cast<Scalar>(values[column]);
            covariates(sample, column) = values[column];
        }
    }

    calls.clear();
    mlma::Matrix<Scalar> covariance = inverse_variance;
    const mlma::CovariateInput<Scalar> covariate_input{
        phenotype_values.data(),
        covariance,
        fixed_effects,
        covariate_count,
        num_indi,
        num_marker,
        reader,
        invert,
    };
    const mlma::Result<Scalar> adjusted = mlma::run_with_covariates(covariate_input);
    if (!check(calls == std::vector<std::pair<int, int>>{{0, num_marker}},
               "MLMA covariate batch block calls differ") ||
        !check(covariance.rows() == 0 && covariance.cols() == 0,
               "MLMA covariate batch run did not clear Vi")) return false;
    for (int marker = 0; marker < num_marker; marker++) {
        Eigen::MatrixXd design(num_indi, covariate_count + 1);
        design.leftCols(covariate_count) = covariates;
        for (int sample = 0; sample < num_indi; sample++) design(sample, covariate_count) = block(sample, marker);
        const Eigen::MatrixXd projected_design = inverse_variance_values * design;
        const Eigen::MatrixXd information = design.transpose() * projected_design;
        const Eigen::MatrixXd inverse_information = information.inverse();
        const Eigen::VectorXd coefficients = inverse_information * (projected_design.transpose() * phenotype);
        const double beta = coefficients[covariate_count];
        const double se = std::sqrt(inverse_information(covariate_count, covariate_count));
        if (!check(close(adjusted.beta_[marker], beta, tolerance),
                   "MLMA covariate batch estimate differs") ||
            !check(close(adjusted.se_[marker], se, tolerance),
                   "MLMA covariate batch standard error differs") ||
            !check(adjusted.pval_[marker] >= 0.0 && adjusted.pval_[marker] <= 1.0,
                   "MLMA covariate batch p-value is invalid")) return false;
    }
    return true;
}

template <typename Scalar>
bool test_large_blocks(double tolerance) {
    float phenotype[] = {0.0f, 1.0f};
    std::vector<std::pair<int, int>> calls;
    const mlma::BlockReader reader = [&calls](int start, int count) {
        calls.emplace_back(start, count);
        Eigen::MatrixXf block(2, count);
        for (int column = 0; column < count; column++) {
            block(0, column) = 0.0f;
            block(1, column) = 1.0f;
        }
        return block;
    };
    mlma::Matrix<Scalar> inverse_variance = mlma::Matrix<Scalar>::Identity(2, 2);
    const mlma::Input<Scalar> input{phenotype, inverse_variance, 2, 10001, reader};
    const mlma::Result<Scalar> result = mlma::run(input);
    if (!check(calls == std::vector<std::pair<int, int>>{{0, 10000}, {10000, 1}},
               "MLMA large block calls differ") ||
        !check(close(result.beta_[10000], 1.0, tolerance) && close(result.se_[10000], 1.0, tolerance),
               "MLMA second-block estimate differs")) return false;

    calls.clear();
    mlma::Matrix<Scalar> covariance = mlma::Matrix<Scalar>::Identity(2, 2);
    mlma::Matrix<Scalar> fixed = mlma::Matrix<Scalar>::Ones(2, 1);
    const mlma::CovariateInput<Scalar> covariate_input{
        phenotype,
        covariance,
        fixed,
        1,
        2,
        10001,
        reader,
        invert,
    };
    const mlma::Result<Scalar> adjusted = mlma::run_with_covariates(covariate_input);
    return check(calls == std::vector<std::pair<int, int>>{{0, 10000}, {10000, 1}},
                 "MLMA covariate large block calls differ") &&
           check(close(adjusted.beta_[10000], 1.0, tolerance) &&
                     close(adjusted.se_[10000], std::sqrt(2.0), tolerance),
                 "MLMA covariate second-block estimate differs");
}

// The batched scan runs through the backend of its execution context, so the
// CPU backend executes it on every host and a host with a Metal device adds
// the dispatch from run and run_with_covariates. The per-marker CPU run on the
// same data stays the reference: only the projection is batched, the
// per-marker statistics keep the CPU arithmetic.
template <typename Scalar>
bool compare_batched_association(const mlma::Result<Scalar>& actual, const mlma::Result<Scalar>& reference,
                                 double tolerance, const char* label) {
    for (Eigen::Index marker = 0; marker < reference.beta_.size(); marker++) {
        if (!check(close(actual.beta_[marker], reference.beta_[marker], tolerance), label) ||
            !check(close(actual.se_[marker], reference.se_[marker], tolerance), label) ||
            !check(close(actual.pval_[marker], reference.pval_[marker], tolerance), label)) return false;
    }
    return true;
}

// The CPU backend keeps the pinned per-marker path in run and
// run_with_covariates, so a CPU context reaches the batched scan through its
// own entry points; a device context goes through the dispatch.
template <typename Scalar>
mlma::Result<Scalar> batched_scan(const mlma::Input<Scalar>& input) {
    if (input.execution_context_.backend == gcta_linalg::BackendKind::Cpu) return mlma::run_batched(input);
    return mlma::run(input);
}

template <typename Scalar>
mlma::Result<Scalar> batched_scan(const mlma::CovariateInput<Scalar>& input) {
    if (input.execution_context_.backend == gcta_linalg::BackendKind::Cpu) {
        return mlma::run_with_covariates_batched(input);
    }
    return mlma::run_with_covariates(input);
}

// The Metal device is the only one a macOS build can reach, so a host without
// Metal (or a build without the backend) compares the CPU batched scan alone.
// Metal initialization faults must fail the test rather than drop Metal.
std::optional<std::vector<gcta_linalg::ExecutionContext>> batched_contexts() {
    std::vector<gcta_linalg::ExecutionContext> contexts(1);
    gcta_linalg::ExecutionContext device;
    device.backend = gcta_linalg::BackendKind::Metal;
    const metal_test::MetalInitOutcome init = metal_test::check_metal_test_subcheck(device);
    if (metal_test::metal_subcheck_skipped(init)) return contexts;
    if (init != metal_test::MetalInitOutcome::Ready) return std::nullopt;
    contexts.push_back(device);
    return contexts;
}

template <typename Scalar>
bool test_batched(double tolerance) {
    const int num_indi = 6;
    const int num_marker = 7;
    Eigen::MatrixXf block(num_indi, num_marker);
    for (int marker = 0; marker < num_marker; marker++) {
        for (int sample = 0; sample < num_indi; sample++) {
            const std::uint32_t state = 1103515245u * static_cast<std::uint32_t>(marker + 1) +
                                        12345u * static_cast<std::uint32_t>(sample + 1) + 1013904223u;
            block(sample, marker) = static_cast<float>((state >> 16) % 3);
        }
        // A monomorphic all-zero marker has no information; keep every
        // compared marker non-degenerate instead.
        bool all_zero = true;
        for (int sample = 0; sample < num_indi; sample++) {
            if (block(sample, marker) != 0.0f) all_zero = false;
        }
        if (all_zero) block(0, marker) = 1.0f;
    }
    // A monomorphic marker with huge calls pushes 1 / info below 1e-30, so the
    // sentinel p-value branch runs on both paths without a NaN.
    for (int sample = 0; sample < num_indi; sample++) block(sample, num_marker - 1) = 1.0e15f;
    const mlma::BlockReader reader = [&block](int, int) {
        return block;
    };
    const std::vector<float> phenotype_values{0.5f, -1.5f, 2.0f, 0.25f, -0.75f, 1.25f};
    mlma::Matrix<Scalar> inverse_variance(num_indi, num_indi);
    for (int row = 0; row < num_indi; row++) {
        for (int column = 0; column < num_indi; column++) {
            inverse_variance(row, column) =
                static_cast<Scalar>((row == column ? 4.0 : 0.0) + 0.01 * (row + 1) * (num_indi - column));
        }
    }
    // The unadjusted projection is compared on the asymmetric matrix above;
    // the covariate path fills the information matrix from XtViX and XtVig, so
    // it needs the symmetric Vi of a real variance-covariance inverse.
    mlma::Matrix<Scalar> symmetric_variance(num_indi, num_indi);
    for (int row = 0; row < num_indi; row++) {
        for (int column = 0; column < num_indi; column++) {
            symmetric_variance(row, column) = static_cast<Scalar>(
                (row == column ? 4.0 : 0.0) +
                0.005 * ((row + 1) * (num_indi - column) + (column + 1) * (num_indi - row)));
        }
    }
    const int covariate_count = 3;
    mlma::Matrix<Scalar> fixed_effects(num_indi, covariate_count);
    for (int sample = 0; sample < num_indi; sample++) {
        // No intercept column: the monomorphic sentinel marker is a constant
        // vector, and an intercept would make the information matrix singular.
        fixed_effects(sample, 0) = static_cast<Scalar>(sample - 2.5);
        fixed_effects(sample, 1) = static_cast<Scalar>(sample % 2 == 0 ? 1.0 : -0.5);
        fixed_effects(sample, 2) = static_cast<Scalar>((sample * 2 + 1) % 3 - 1);
    }

    mlma::Matrix<Scalar> reference_variance = inverse_variance;
    const mlma::Input<Scalar> reference_input{
        phenotype_values.data(), reference_variance, num_indi, num_marker, reader};
    const mlma::Result<Scalar> reference = mlma::run(reference_input);

    mlma::Matrix<Scalar> reference_fixed = fixed_effects;
    mlma::Matrix<Scalar> reference_covariance = symmetric_variance;
    const mlma::CovariateInput<Scalar> reference_covariate_input{
        phenotype_values.data(), reference_covariance, reference_fixed, covariate_count, num_indi, num_marker,
        reader, invert};
    const mlma::Result<Scalar> reference_adjusted = mlma::run_with_covariates(reference_covariate_input);

    // The screened spelling of the adjusted path (no covariates) keeps the
    // same statistics as the CPU path.
    mlma::Matrix<Scalar> reference_empty_fixed(num_indi, 0);
    mlma::Matrix<Scalar> reference_empty_covariance = symmetric_variance;
    const mlma::CovariateInput<Scalar> reference_empty_input{
        phenotype_values.data(), reference_empty_covariance, reference_empty_fixed, 0, num_indi, num_marker,
        reader, invert};
    const mlma::Result<Scalar> reference_empty = mlma::run_with_covariates(reference_empty_input);
    if (!check(reference.pval_[num_marker - 1] == 2.0, "MLMA batched sentinel reference differs") ||
        !check(reference_empty.pval_[num_marker - 1] == 2.0,
               "MLMA batched empty-covariate sentinel reference differs"))
        return false;

    const auto contexts = batched_contexts();
    if (!contexts.has_value()) return false;
    for (const gcta_linalg::ExecutionContext& context : *contexts) {
        mlma::Matrix<Scalar> batched_variance = inverse_variance;
        const mlma::Input<Scalar> batched_input{
            phenotype_values.data(), batched_variance, num_indi, num_marker, reader, context};
        const mlma::Result<Scalar> batched = batched_scan(batched_input);
        if (!check(batched_variance.rows() == 0 && batched_variance.cols() == 0,
                   "MLMA batched run did not clear Vi") ||
            !compare_batched_association(batched, reference, tolerance, "MLMA batched estimate differs"))
            return false;

        mlma::Matrix<Scalar> batched_fixed = fixed_effects;
        mlma::Matrix<Scalar> batched_covariance = symmetric_variance;
        const mlma::CovariateInput<Scalar> batched_covariate_input{
            phenotype_values.data(), batched_covariance, batched_fixed, covariate_count, num_indi, num_marker,
            reader, invert, context};
        const mlma::Result<Scalar> batched_adjusted = batched_scan(batched_covariate_input);
        if (!check(batched_covariance.rows() == 0 && batched_covariance.cols() == 0,
                   "MLMA batched covariate run did not clear Vi") ||
            !compare_batched_association(batched_adjusted, reference_adjusted, tolerance,
                                         "MLMA batched covariate estimate differs"))
            return false;

        mlma::Matrix<Scalar> batched_empty_fixed(num_indi, 0);
        mlma::Matrix<Scalar> batched_empty_covariance = symmetric_variance;
        const mlma::CovariateInput<Scalar> batched_empty_input{
            phenotype_values.data(), batched_empty_covariance, batched_empty_fixed, 0, num_indi, num_marker,
            reader, invert, context};
        const mlma::Result<Scalar> batched_empty = batched_scan(batched_empty_input);
        if (!compare_batched_association(batched_empty, reference_empty, tolerance,
                                         "MLMA batched empty-covariate estimate differs"))
            return false;
    }
    return true;
}

// A block past 10000 markers splits the read in two, and each block runs in
// sub-batches of at most 1024 markers: this pins both batch loops.
template <typename Scalar>
bool test_batched_blocks(double tolerance) {
    const int num_indi = 2;
    const int num_marker = 10001;
    const auto large_block = [](int start, int count) {
        Eigen::MatrixXf block(2, count);
        for (int column = 0; column < count; column++) {
            block(0, column) = static_cast<float>((start + column) % 3);
            block(1, column) = static_cast<float>(1 + (start + column) % 2);
        }
        return block;
    };
    std::vector<std::pair<int, int>> reference_calls;
    const mlma::BlockReader reference_reader = [&reference_calls, &large_block](int start, int count) {
        reference_calls.emplace_back(start, count);
        return large_block(start, count);
    };
    const float phenotype[] = {0.0f, 1.0f};

    mlma::Matrix<Scalar> reference_variance = mlma::Matrix<Scalar>::Identity(num_indi, num_indi);
    const mlma::Input<Scalar> reference_input{
        phenotype, reference_variance, num_indi, num_marker, reference_reader};
    const mlma::Result<Scalar> reference = mlma::run(reference_input);
    if (!check(reference_calls == std::vector<std::pair<int, int>>{{0, 10000}, {10000, 1}},
               "MLMA batched large block reference calls differ"))
        return false;

    mlma::Matrix<Scalar> reference_fixed(num_indi, 1);
    reference_fixed(0, 0) = 1.0;
    reference_fixed(1, 0) = 0.0;
    mlma::Matrix<Scalar> reference_covariance = mlma::Matrix<Scalar>::Identity(num_indi, num_indi);
    const mlma::CovariateInput<Scalar> reference_covariate_input{
        phenotype, reference_covariance, reference_fixed, 1, num_indi, num_marker, reference_reader, invert};
    const mlma::Result<Scalar> reference_adjusted = mlma::run_with_covariates(reference_covariate_input);

    const auto contexts = batched_contexts();
    if (!contexts.has_value()) return false;
    for (const gcta_linalg::ExecutionContext& context : *contexts) {
        std::vector<std::pair<int, int>> batched_calls;
        const mlma::BlockReader batched_reader = [&batched_calls, &large_block](int start, int count) {
            batched_calls.emplace_back(start, count);
            return large_block(start, count);
        };
        mlma::Matrix<Scalar> batched_variance = mlma::Matrix<Scalar>::Identity(num_indi, num_indi);
        const mlma::Input<Scalar> batched_input{
            phenotype, batched_variance, num_indi, num_marker, batched_reader, context};
        const mlma::Result<Scalar> batched = batched_scan(batched_input);
        if (!check(batched_calls == std::vector<std::pair<int, int>>{{0, 10000}, {10000, 1}},
                   "MLMA batched split block calls differ") ||
            !compare_batched_association(batched, reference, tolerance, "MLMA batched batch estimate differs"))
            return false;

        std::vector<std::pair<int, int>> batched_covariate_calls;
        const mlma::BlockReader batched_covariate_reader = [&batched_covariate_calls, &large_block](int start,
                                                                                                    int count) {
            batched_covariate_calls.emplace_back(start, count);
            return large_block(start, count);
        };
        mlma::Matrix<Scalar> batched_fixed(num_indi, 1);
        batched_fixed(0, 0) = 1.0;
        batched_fixed(1, 0) = 0.0;
        mlma::Matrix<Scalar> batched_covariance = mlma::Matrix<Scalar>::Identity(num_indi, num_indi);
        const mlma::CovariateInput<Scalar> batched_covariate_input{
            phenotype, batched_covariance, batched_fixed, 1, num_indi, num_marker, batched_covariate_reader, invert,
            context};
        const mlma::Result<Scalar> batched_adjusted = batched_scan(batched_covariate_input);
        if (!check(batched_covariate_calls == std::vector<std::pair<int, int>>{{0, 10000}, {10000, 1}},
                   "MLMA batched covariate large block calls differ") ||
            !compare_batched_association(batched_adjusted, reference_adjusted, tolerance,
                                         "MLMA batched covariate batch estimate differs"))
            return false;
    }
    return true;
}

} // namespace

int main() {
    return test_association_writer() && test_loco_chromosomes() && test_association_phenotype<float>() && test_association_phenotype<double>() && test_loco_grm<float>() && test_loco_grm<double>() &&
                   test_copy_grm<float>() && test_copy_grm<double>() &&
                   test_copy_flat_grm<float>() && test_copy_flat_grm<double>() &&
                   test_align_grm_values<float>() && test_align_grm_values<double>() &&
                   test_align_grm<float>() && test_align_grm<double>() &&
                   test_subtract_grm<float>(2e-5) && test_subtract_grm<double>(2e-5) &&
                   test_small<float>(2e-5) && test_small<double>(2e-5) &&
                   test_batch_blocks<float>(2e-5) && test_batch_blocks<double>(2e-5) &&
                   test_large_blocks<float>(2e-5) && test_large_blocks<double>(2e-5) &&
                   test_batched<float>(1e-4) && test_batched<double>(1e-4) &&
                   test_batched_blocks<float>(1e-4) && test_batched_blocks<double>(1e-4)
               ? 0
               : 1;
}
