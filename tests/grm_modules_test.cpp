#include "analysis/grm/GRMManipulation.h"
#include "analysis/grm/GRMBuilder.h"
#include "analysis/grm/DenseGRM.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/grm/GRMPruning.h"
#include "analysis/pca/ProjectLoading.h"

#include "data/individual/BitRow.hpp"

#include "infra/mask_counts.h"

#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "backend/metal/metal_test_init.h"

#include <Eigen/Dense>

#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <initializer_list>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

BitRows make_bits(std::initializer_list<std::initializer_list<bool>> rows) {
    BitRows bits;
    bits.reserve(rows.size());
    for (const auto& row_bits : rows) {
        BitRow row(row_bits.size());
        std::size_t i = 0;
        for (bool bit : row_bits) row[i++] = bit;
        bits.push_back(std::move(row));
    }
    return bits;
}

bool test_file_names() {
    std::istringstream ordered("third.grm\nfirst.grm\nsecond.grm\n");
    if (!check(grm_merge::read_file_names(ordered) ==
                   std::vector<std::string>({"third.grm", "first.grm", "second.grm"}),
               "GRM file name order differs")) return false;

    std::istringstream separated(" \talpha.grm \t\n\t beta.grm  \n");
    if (!check(grm_merge::read_file_names(separated) ==
                   std::vector<std::string>({"alpha.grm", "beta.grm"}),
               "GRM file name tabs and spaces differ")) return false;

    std::istringstream empty_lines("\n\nalpha.grm\n\n");
    if (!check(grm_merge::read_file_names(empty_lines) == std::vector<std::string>({"alpha.grm"}),
               "GRM file name raw empty lines differ")) return false;

    std::istringstream whitespace_only(" \t \n\t\n");
    if (!check(grm_merge::read_file_names(whitespace_only).empty(),
               "GRM file name whitespace-only lines differ")) return false;

    std::istringstream multiple("alpha.grm\nbeta.grm gamma.grm\ndelta.grm,epsilon.grm\n"
                                "zeta.grm;eta.grm\n theta.grm\tiota.grm\nkappa.grm\n");
    if (!check(grm_merge::read_file_names(multiple) ==
                   std::vector<std::string>({"alpha.grm", "kappa.grm"}),
               "GRM file name multi-token lines differ")) return false;

    std::istringstream separators(",alpha.grm;\n;beta.grm,\n");
    if (!check(grm_merge::read_file_names(separators) ==
                   std::vector<std::string>({"alpha.grm", "beta.grm"}),
               "GRM file name leading and trailing separators differ")) return false;

    std::istringstream carriage_returns("\r\nalpha.grm\r\nbeta.grm\r\n");
    if (!check(grm_merge::read_file_names(carriage_returns) ==
                   std::vector<std::string>({"alpha.grm", "beta.grm"}),
               "GRM file name CRLF handling differs")) return false;

    std::istringstream embedded_carriage_return("alpha.grm\rbeta.grm\n");
    if (!check(grm_merge::read_file_names(embedded_carriage_return).empty(),
               "GRM file name embedded carriage return handling differs")) return false;

    std::istringstream outside_pool("alpha.grm\vbeta.grm\n\valpha.grm\v\n");
    if (!check(grm_merge::read_file_names(outside_pool) == std::vector<std::string>({"alpha.grm"}),
               "GRM file name non-pool character handling differs")) return false;

    std::istringstream empty("");
    return check(grm_merge::read_file_names(empty).empty(), "GRM file name empty input differs");
}

bool test_sample_table() {
    grm_merge::IdFile ids;
    ids.family_ids_ = {"F1", "F2", "F1"};
    ids.individual_ids_ = {"I1", "I1", "I3"};
    ids.ids_ = {"F1:I1", "F2:I1", "F1:I3"};
    const grm_merge::Samples samples = grm_merge::make_sample_table(ids);
    if (!check(samples.family_ids_ == ids.family_ids_ && samples.individual_ids_ == ids.individual_ids_ &&
                   samples.keep_ == std::vector<int>({0, 1, 2}),
               "sample table IDs or keep order differs") ||
        !check(samples.id_map_.size() == 3 && samples.id_map_.at("F1:I1") == 0 &&
                   samples.id_map_.at("F2:I1") == 1 && samples.id_map_.at("F1:I3") == 2,
               "sample table ID map differs")) return false;

    ids.ids_ = {"F1:I1", "F1:I1"};
    const grm_merge::Samples repeated = grm_merge::make_sample_table(ids);
    return check(repeated.keep_ == std::vector<int>({0, 1}) && repeated.id_map_.at("F1:I1") == 0,
                 "sample table repeated key differs");
}

bool test_pruning() {
    Eigen::MatrixXd matrix = Eigen::MatrixXd::Constant(4, 4, 2.0);
    matrix(1, 3) = 0.25;
    matrix(3, 3) = 3.0;
    matrix(1, 1) = 4.0;
    Eigen::MatrixXf counts = Eigen::MatrixXf::Constant(4, 4, 10.0f);
    counts(1, 3) = 7.0f;
    counts(3, 3) = 8.0f;
    counts(1, 1) = 9.0f;

    grm_pruning::apply(matrix, counts, {3, 1}, 0.5, true);
    if (!check(matrix.rows() == 2 && matrix.cols() == 2, "pruned matrix dimensions differ") ||
        !check(counts.rows() == 2 && counts.cols() == 2, "pruned count dimensions differ") ||
        !check(matrix(0, 0) == 3.0 && matrix(1, 0) == 0.0 && matrix(1, 1) == 4.0,
               "pruned matrix values differ") ||
        !check(counts(0, 0) == 8.0f && counts(1, 0) == 7.0f && counts(1, 1) == 9.0f,
               "pruned counts differ")) return false;

    matrix(1, 0) = 0.25;
    grm_pruning::apply(matrix, counts, {0, 1}, 0.5, false);
    return check(matrix(1, 0) == 0.0, "threshold-only pruning differs");
}

bool test_subset() {
    Eigen::MatrixXd matrix(4, 4);
    matrix << 1.5, 101.0, 102.0, 103.0,
        2.25, 2.5, 112.0, 113.0,
        3.25, 3.5, 3.75, 123.0,
        4.25, 4.5, 4.75, 5.0;
    const std::vector<int> keep{1, 3};
    const std::vector<int> expected_keep(keep);
    grm_manipulation::subset(matrix, keep);
    if (!check(matrix.rows() == 2 && matrix.cols() == 2,
               "subset double matrix dimensions differ") ||
        !check(matrix(0, 0) == 2.5 && matrix(1, 0) == 4.5 && matrix(1, 1) == 5.0,
               "subset double matrix values differ") ||
        !check(keep == expected_keep, "subset double keep order differs")) return false;

    Eigen::MatrixXf float_matrix(4, 4);
    float_matrix << 1.5f, 101.0f, 102.0f, 103.0f,
        2.25f, 2.5f, 112.0f, 113.0f,
        3.25f, 3.5f, 3.75f, 123.0f,
        4.25f, 4.5f, 4.75f, 5.0f;
    const std::vector<int> float_keep{1, 3};
    const std::vector<int> expected_float_keep(float_keep);
    grm_manipulation::subset(float_matrix, float_keep);
    return check(float_matrix.rows() == 2 && float_matrix.cols() == 2,
                 "subset float matrix dimensions differ") &&
           check(float_matrix(0, 0) == 2.5f && float_matrix(1, 0) == 4.5f &&
                     float_matrix(1, 1) == 5.0f,
                 "subset float matrix values differ") &&
           check(float_keep == expected_float_keep, "subset float keep order differs");
}

bool test_adjust_and_dosage_compensate() {
    Eigen::MatrixXd original = Eigen::MatrixXd::Zero(4, 4);
    original.diagonal() << 1.10, 1.00, 0.90, 1.05;
    original(1, 0) = original(0, 1) = 0.40;
    original(2, 0) = original(0, 2) = -0.20;
    original(2, 1) = original(1, 2) = 0.30;
    original(3, 0) = original(0, 3) = 0.10;
    original(3, 1) = original(1, 3) = -0.10;
    original(3, 2) = original(2, 3) = 0.25;

    Eigen::MatrixXf counts(4, 4);
    counts.setConstant(500.0f);
    counts.diagonal() << 1000.0f, 1000.0f, 1000.0f, 1000.0f;
    counts(3, 2) = counts(2, 3) = 0.0f;
    const std::vector<int> keep{0, 2, 3};
    const double factor = 0.001;

    // Independent evaluation of the sampling-error adjustment on the kept set.
    double diag_mean = 0.0;
    double off_mean = 0.0;
    for (int index : keep) diag_mean += original(index, index);
    for (std::size_t i = 0; i < keep.size(); i++) {
        for (std::size_t j = 0; j < i; j++) off_mean += original(keep[i], keep[j]);
    }
    diag_mean /= keep.size();
    off_mean /= 0.5 * keep.size() * (keep.size() - 1.0);
    double diag_variance = 0.0;
    double off_variance = 0.0;
    for (int index : keep) diag_variance += (original(index, index) - diag_mean) * (original(index, index) - diag_mean);
    for (std::size_t i = 0; i < keep.size(); i++) {
        for (std::size_t j = 0; j < i; j++) {
            off_variance += (original(keep[i], keep[j]) - off_mean) * (original(keep[i], keep[j]) - off_mean);
        }
    }
    diag_variance /= keep.size() - 1.0;
    off_variance /= 0.5 * keep.size() * (keep.size() - 1.0) - 1.0;

    Eigen::MatrixXd expected = original;
    for (int index : keep) {
        if (original(index, index) > 0) {
            expected(index, index) =
                1.0 + (1.0 - (factor + 1.0 / counts(index, index)) / diag_variance) * (original(index, index) - 1.0);
        }
    }
    for (std::size_t i = 0; i < keep.size(); i++) {
        for (std::size_t j = 0; j < i; j++) {
            if (counts(keep[i], keep[j]) > 0) {
                const double scaled = original(keep[i], keep[j]) *
                                      (1.0 - (factor + 1.0 / counts(keep[i], keep[j])) / off_variance);
                expected(keep[i], keep[j]) = scaled;
                expected(keep[j], keep[i]) = scaled;
            }
        }
    }

    Eigen::MatrixXd adjusted = original;
    grm_manipulation::adjust(adjusted, counts, keep, factor);
    if (!check((adjusted - expected).cwiseAbs().maxCoeff() < 1e-12,
               "adjust must match the symmetric formula on both triangles") ||
        !check((adjusted - adjusted.transpose()).cwiseAbs().maxCoeff() == 0.0,
               "adjust must leave a symmetric matrix")) return false;

    for (const int mode : {0, 1}) {
        const double first_scale = mode == 1 ? 2.0 : 0.5;
        const double second_scale = mode == 1 ? std::sqrt(2.0) : std::sqrt(0.5);
        Eigen::MatrixXd compensated = original;
        const std::vector<int> sex_codes{1, 1, 2, 2};
        grm_manipulation::dosage_compensate(compensated, {0, 1, 2, 3}, sex_codes, mode);
        Eigen::MatrixXd expected_compensated = original;
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j <= i; j++) {
                const int product = sex_codes[i] * sex_codes[j];
                const double scaled = product == 1   ? original(i, j) * first_scale
                                      : product == 2 ? original(i, j) * second_scale
                                                     : original(i, j);
                expected_compensated(i, j) = scaled;
                expected_compensated(j, i) = scaled;
            }
        }
        if (!check((compensated - expected_compensated).cwiseAbs().maxCoeff() < 1e-12,
                   "dosage_compensate must scale the expected entries") ||
            !check((compensated - compensated.transpose()).cwiseAbs().maxCoeff() == 0.0,
                   "dosage_compensate must leave a symmetric matrix")) return false;
    }

    // With a subset keep list the positional indexing is legacy-pinned (K26);
    // what matters here is that both triangles still receive the same value.
    Eigen::MatrixXd subset_compensated = original;
    grm_manipulation::dosage_compensate(subset_compensated, keep, {1, 1, 2, 2}, 0);
    return check((subset_compensated - subset_compensated.transpose()).cwiseAbs().maxCoeff() == 0.0,
                 "subset dosage_compensate must leave a symmetric matrix");
}

template <typename T>
bool test_projection(const std::filesystem::path& directory, const std::string& name,
                     double tolerance) {
    const std::string loading_prefix = (directory / (name + "_weights")).string();
    const std::string output_prefix = (directory / (name + "_projection")).string();
    {
        std::ofstream loading(loading_prefix + ".pcl");
        loading << "SNP A1 A2 mu pc1_loading pc2_loading\n"
                   "rs0 A G 1.0 0.5 -0.25\n"
                   "rs1 G A 1.0 0.25 0.5\n"
                   "rsMissing A G 1.0 1.0 1.0\n";
    }

    std::vector<int> include{0, 1};
    std::vector<std::string> reference_alleles{"A", "A"};
    const BitRows snp1 = make_bits({
        {true, true, false},
        {true, false, false},
    });
    const BitRows snp2 = make_bits({
        {true, false, false},
        {true, true, false},
    });
    const project_loading::Input input{
        {0, 1, 2},
        snp1,
        snp2,
        include,
        {"rs0", "rs1"},
        {"A", "G"},
        {"G", "A"},
        reference_alleles,
        {"F0", "F0", "F0"},
        {"I0", "I1", "I2"},
    };
    project_loading::project<T>(loading_prefix, output_prefix, 2, input);

    if (!check(include == std::vector<int>({0, 1}), "projection include order differs") ||
        !check(reference_alleles == std::vector<std::string>({"A", "G"}),
               "projection reference alleles differ")) return false;
    std::ifstream missing(output_prefix + ".proj.missnp");
    std::ostringstream missing_contents;
    missing_contents << missing.rdbuf();
    if (!check(missing_contents.str() == "rsMissing\n", "projection missing-SNP report differs")) return false;

    std::ifstream projected(output_prefix + ".proj.eigenvec");
    const double scale = std::sqrt(2.0);
    const double expected[3][2] = {
        {0.75 * scale, 0.25 * scale},
        {0.0, 0.0},
        {-0.75 * scale, -0.25 * scale},
    };
    for (int sample = 0; sample < 3; sample++) {
        std::string family;
        std::string individual;
        double first = 0.0;
        double second = 0.0;
        if (!check(static_cast<bool>(projected >> family >> individual >> first >> second),
                   "projection output row is incomplete") ||
            !check(family == "F0" && individual == "I" + std::to_string(sample),
                   "projection output IDs differ")) return false;
        if (std::abs(first - expected[sample][0]) >= tolerance ||
            std::abs(second - expected[sample][1]) >= tolerance) {
            std::cerr << std::setprecision(17) << name << " projection sample " << sample << " got "
                      << first << " " << second << ", expected " << expected[sample][0] << " "
                      << expected[sample][1] << ", differences " << std::abs(first - expected[sample][0])
                      << " " << std::abs(second - expected[sample][1]) << std::endl;
            return false;
        }
    }
    return true;
}

struct BuilderProductRun {
    Eigen::MatrixXd full_matrix_;
    Eigen::MatrixXd expected_matrix_;
    dense_grm::MatrixData artifact_;
    std::string ids_;
    std::string output_prefix_;
};

BuilderProductRun run_builder_product(const gcta_linalg::ExecutionContext& context,
                                      const std::string& output_prefix, const std::vector<int>& keep) {
    Eigen::MatrixXf genotypes(4, 3);
    genotypes << 1.0f, 0.0f, 2.0f,
        0.0f, 1.0f, 1.0f,
        2.0f, 1.0f, 0.0f,
        1.0f, -1.0f, 1.0f;
    const std::vector<int> include{0, 1, 2};
    const std::vector<double> mu{0.5, 0.5, 0.5};
    Eigen::VectorXd marker_sd = Eigen::VectorXd::Ones(3);
    Eigen::MatrixXd matrix;
    Eigen::MatrixXf counts;
    const std::vector<std::string> family_ids(4, "F1");
    const std::vector<std::string> individual_ids{"I0", "I1", "I2", "I3"};

    Eigen::MatrixXd expected = genotypes.cast<double>() * genotypes.cast<double>().transpose();
    const int num_indi = static_cast<int>(keep.size());
    const int num_marker = static_cast<int>(include.size());
    for (int j = 0; j < num_indi; j++) {
        for (int i = j; i < num_indi; i++) {
            const double value = expected(i, j) / num_marker;
            expected(i, j) = value;
            expected(j, i) = value;
        }
    }

    grm_builder::Input input{genotypes, matrix, counts, include, keep, mu, marker_sd,
                             false, false, false, true, 0, false, false, false, false,
                             family_ids, individual_ids, output_prefix};
    grm_builder::build(context, input);
    dense_grm::MatrixData artifact = dense_grm::read(output_prefix, num_indi, true, false, false);
    std::ifstream id_file(output_prefix + ".grm.id");
    std::ostringstream ids;
    ids << id_file.rdbuf();
    return {matrix, expected, std::move(artifact), ids.str(), output_prefix};
}

// A full keep_ match needs only the product's lower triangle (Metal dispatches
// SYRK), while subpopulation matching can shrink keep_ after recoding, leaving
// a larger product matrix whose strict upper triangle is copied into matrix_
// (so Metal must use full GEMM for partial and zero matches).
// Only an unbuilt Metal backend or a missing Metal device skips this sub-check.
bool test_grm_builder_metal_subpopulation_edges() {
    gcta_linalg::ExecutionContext metal_context;
    metal_context.backend = gcta_linalg::BackendKind::Metal;
    metal_context.num_threads = 1;
    const metal_test::MetalInitOutcome init = metal_test::check_metal_test_subcheck(metal_context);
    if (!metal_test::metal_subcheck_skipped(init) && init != metal_test::MetalInitOutcome::Ready) return false;
    const bool run_metal = init == metal_test::MetalInitOutcome::Ready;
    gcta_linalg::ExecutionContext cpu_context;
    cpu_context.num_threads = 1;

    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_grm_builder_metal_" +
                            std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const auto matrices_close = [](const auto& first, const auto& second, double tolerance) {
        if (first.rows() != second.rows() || first.cols() != second.cols()) return false;
        if (first.size() == 0) return true;
        return (first - second).cwiseAbs().maxCoeff() <= tolerance;
    };
    const std::vector<std::vector<int>> scenarios{{0, 1, 2, 3}, {0, 1}, {}};
    const std::vector<std::string> names{"full", "partial", "zero"};
    for (std::size_t scenario = 0; scenario < scenarios.size(); scenario++) {
        const std::vector<int>& keep = scenarios[scenario];
        const std::string& name = names[scenario];
        const BuilderProductRun cpu = run_builder_product(cpu_context, (directory / (name + "_cpu")).string(), keep);
        const int num_indi = static_cast<int>(keep.size());
        const auto expected_artifact = cpu.expected_matrix_.topLeftCorner(num_indi, num_indi);
        std::string expected_ids;
        for (int sample : keep) expected_ids += "F1\tI" + std::to_string(sample) + "\n";

        // CPU oracle checks run on every host, including without Metal.
        bool passed =
            check(matrices_close(cpu.full_matrix_, cpu.expected_matrix_, 2e-6),
                  "CPU subpopulation full product differs from its oracle") &&
            check(matrices_close(cpu.artifact_.matrix_, expected_artifact, 2e-6),
                  "CPU subpopulation GRM artifact differs from its oracle") &&
            check(cpu.ids_ == expected_ids, "CPU subpopulation GRM IDs differ") &&
            check(keep.size() != 0 ||
                      (std::filesystem::file_size(cpu.output_prefix_ + ".grm.bin") == 0 &&
                       std::filesystem::file_size(cpu.output_prefix_ + ".grm.N.bin") == 0),
                  "Zero-match CPU GRM artifacts are not empty");
        if (run_metal) {
            const BuilderProductRun metal = run_builder_product(metal_context, (directory / (name + "_metal")).string(), keep);
            passed =
                check(matrices_close(metal.full_matrix_, metal.expected_matrix_, 2e-6),
                      "Metal subpopulation full product contains an invalid triangle") &&
                check(matrices_close(cpu.artifact_.matrix_, metal.artifact_.matrix_, 2e-6) &&
                          matrices_close(cpu.artifact_.counts_, metal.artifact_.counts_, 0.0),
                      "CPU and Metal subpopulation GRM artifacts differ") &&
                check(cpu.ids_ == metal.ids_ && metal.ids_ == expected_ids,
                      "CPU and Metal subpopulation GRM IDs differ") &&
                check(keep.size() != 0 ||
                          (std::filesystem::file_size(metal.output_prefix_ + ".grm.bin") == 0 &&
                           std::filesystem::file_size(metal.output_prefix_ + ".grm.N.bin") == 0),
                      "Zero-match Metal GRM artifacts are not empty") &&
                passed;
        }
        if (!passed) {
            std::filesystem::remove_all(directory);
            return false;
        }
    }
    std::filesystem::remove_all(directory);
    return true;
}

// Default CPU grm_builder::build must keep the exact legacy gemm lower triangle
// and symmetric scaling: every matrix_ entry is bit-identical to forming
// gemm(X, X^T) through gcta_linalg::gemm and dividing by the float count.
bool test_grm_builder_cpu_pinned_product() {
    const int num_indi = 5;
    const int num_marker = 23;
    Eigen::MatrixXf genotypes(num_indi, num_marker);
    for (int col = 0; col < num_marker; col++) {
        for (int row = 0; row < num_indi; row++) {
            genotypes(row, col) = 0.25f * static_cast<float>((row * 11 + col * 7) % 17) - 1.5f;
        }
    }
    const Eigen::MatrixXf original_genotypes = genotypes;
    const std::vector<int> include(num_marker, 0);
    const std::vector<int> keep{0, 1, 2, 3, 4};
    const std::vector<double> mu(num_marker, 0.5);
    Eigen::VectorXd marker_sd = Eigen::VectorXd::Ones(num_marker);
    Eigen::MatrixXd matrix;
    Eigen::MatrixXf counts;
    const std::vector<std::string> family_ids(num_indi, "F1");
    const std::vector<std::string> individual_ids{"I0", "I1", "I2", "I3", "I4"};
    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_grm_builder_cpu_pinned_" +
                            std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const std::string output_prefix = (directory / "grm").string();
    grm_builder::Input input{genotypes, matrix, counts, include, keep, mu, marker_sd,
                             false, false, false, true, 0, false, false, false, false,
                             family_ids, individual_ids, output_prefix};

    gcta_linalg::ExecutionContext cpu_context;
    cpu_context.num_threads = 1;
    grm_builder::build(cpu_context, input);

    Eigen::MatrixXf expected_product(num_indi, num_indi);
    gcta_linalg::gemm<float>(
        cpu_context, gcta_linalg::ConstMatrixView<float>(original_genotypes),
        gcta_linalg::ConstMatrixView<float>(original_genotypes),
        gcta_linalg::MatrixView<float>(expected_product), gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes);

    bool bitwise_equal = matrix.rows() == num_indi && matrix.cols() == num_indi;
    for (int j = 0; j < num_indi && bitwise_equal; j++) {
        for (int i = 0; i < num_indi; i++) {
            const double expected_value =
                static_cast<double>(expected_product(i, j)) / static_cast<double>(counts(i, j));
            if (std::memcmp(&matrix(i, j), &expected_value, sizeof(double)) != 0) {
                bitwise_equal = false;
                break;
            }
        }
    }
    const Eigen::MatrixXd stored_as_float = matrix.cast<float>().cast<double>();
    const bool artifact_equal =
        dense_grm::read(output_prefix, num_indi, true, false, false).matrix_ == stored_as_float;
    std::filesystem::remove_all(directory);
    return check(bitwise_equal && artifact_equal,
                 "CPU grm_builder product is not bit-identical to the legacy gemm product");
}

// Association-only builds (the mlma path) standardize the marker standard
// deviations and genotypes in place and must not write a GRM file.
bool test_grm_builder_association_only() {
    Eigen::MatrixXf genotypes(3, 2);
    genotypes << 0.0f, 1.0f,
        2.0f, 0.5f,
        -1.0f, 0.0f;
    Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(3, 3);
    Eigen::MatrixXf counts = Eigen::MatrixXf::Zero(3, 3);
    const std::vector<int> include{0, 1};
    const std::vector<int> keep{0, 1, 2};
    const std::vector<double> mu{0.5, 0.5};
    Eigen::VectorXd marker_sd = Eigen::VectorXd::Constant(2, 2.0);
    const std::vector<std::string> family_ids{"F1", "F1", "F1"};
    const std::vector<std::string> individual_ids{"I0", "I1", "I2"};
    const auto directory = std::filesystem::temp_directory_path() / "gcta_grm_builder_association_only";
    std::filesystem::remove_all(directory);
    std::filesystem::create_directories(directory);
    const std::string output_prefix = (directory / "grm").string();
    grm_builder::Input input{genotypes, matrix, counts, include, keep, mu, marker_sd,
                             false, false, false, true, 0, true, false, false, false,
                             family_ids, individual_ids, output_prefix};
    grm_builder::build(gcta_linalg::ExecutionContext{}, input);
    const bool passed = check(marker_sd[0] == 0.5 && genotypes(0, 1) == 0.5f,
                              "association-only build did not standardize the genotypes") &&
                        check(!std::filesystem::exists(output_prefix + ".grm.bin"),
                              "association-only build wrote a GRM file");
    std::filesystem::remove_all(directory);
    return passed;
}

// More than one 64-marker word with a missing rate above 1/64 exercises the
// missing-mask counting path, including missing positions on word boundaries.
bool test_grm_builder_missing_masks() {
    const int num_indi = 4;
    const int num_marker = 130;
    Eigen::MatrixXf genotypes = Eigen::MatrixXf::Constant(num_indi, num_marker, 1.0f);
    const std::vector<std::vector<int>> missing_positions{
        {0, 63, 64, 129},
        {63, 64, 65, 128},
        {0, 64, 127},
        {},
    };
    for (int i = 0; i < num_indi; i++) {
        for (int position : missing_positions[i]) genotypes(i, position) = 2e5f;
    }
    Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(num_indi, num_indi);
    Eigen::MatrixXf counts = Eigen::MatrixXf::Zero(num_indi, num_indi);
    std::vector<int> include(num_marker);
    for (int marker = 0; marker < num_marker; marker++) include[marker] = marker;
    const std::vector<int> keep{0, 1, 2, 3};
    const std::vector<double> mu(num_marker, 0.5);
    Eigen::VectorXd marker_sd = Eigen::VectorXd::Constant(num_marker, 1.0);
    const std::vector<std::string> family_ids{"F1", "F1", "F1", "F1"};
    const std::vector<std::string> individual_ids{"I0", "I1", "I2", "I3"};
    const std::string output_prefix = "gcta_grm_builder_missing_masks";
    grm_builder::Input input{genotypes, matrix, counts, include, keep, mu, marker_sd,
                             false, false, false, true, 0, true, false, true, false,
                             family_ids, individual_ids, output_prefix};
    grm_builder::build(gcta_linalg::ExecutionContext{}, input);

    Eigen::MatrixXf expected(num_indi, num_indi);
    expected << 126.0f, 124.0f, 125.0f, 126.0f,
        124.0f, 126.0f, 124.0f, 126.0f,
        125.0f, 124.0f, 127.0f, 127.0f,
        126.0f, 126.0f, 127.0f, 130.0f;
    return check((input.counts_ - expected).cwiseAbs().maxCoeff() == 0.0f,
                 "missing-mask GRM counts differ from the exact pairwise counts") &&
           check((input.counts_ - input.counts_.transpose()).cwiseAbs().maxCoeff() == 0.0f,
                 "missing-mask GRM counts are not symmetric");
}

std::uint32_t reference_popcount(std::uint64_t word) {
    std::uint32_t bits = 0;
    for (int bit = 0; bit < 64; bit++) {
        if ((word >> bit) & 1ULL) bits++;
    }
    return bits;
}

// Direct oracle tests for the infra missing-count kernels used by GRM::n_thread
// and the N-matrix sample counts. Guards around the output slice catch writes
// outside the exact [count) / packed-triangle span.
bool test_mask_count_kernels() {
    constexpr std::size_t guard = 8;
    const std::uint32_t canary = 0xA5A5A5A5U;

    for (const int count : {0, 1, 7, 63, 64, 65, 129}) {
        std::vector<std::uint32_t> storage(guard + static_cast<std::size_t>(count) + guard, canary);
        for (int i = 0; i < count; i++) {
            storage[guard + static_cast<std::size_t>(i)] =
                i % 3 == 0 ? 0xFFFFFFFEU : static_cast<std::uint32_t>(i * 17);
        }
        std::vector<std::uintptr_t> masks(static_cast<std::size_t>(count) + 1, 0);
        std::uint64_t state = 0x51ED270B12345678ULL ^ static_cast<std::uint64_t>(count);
        for (int i = 0; i < count; i++) {
            state = state * 6364136223846793005ULL + 1442695040888963407ULL;
            const std::uintptr_t value = i % 5 == 0 ? 0 : (i % 5 == 1 ? ~std::uintptr_t{0} : state);
            masks[static_cast<std::size_t>(i)] = value;
        }
        std::vector<std::uint32_t> expected = storage;
        for (int i = 0; i < count; i++) {
            expected[guard + static_cast<std::size_t>(i)] +=
                reference_popcount(static_cast<std::uint64_t>(masks[static_cast<std::size_t>(i)]));
        }

        infra::accumulate_sample_missing_counts(storage.data() + guard, masks.data(), count);
        if (!check(storage == expected, "accumulate_sample_missing_counts differs from oracle or touched guards")) {
            return false;
        }
    }

    const std::vector<std::pair<int, int>> ranges = {
        {0, 0},
        {0, 1},
        {0, 2},
        {0, 3},
        {0, 4},
        {0, 5},
        {0, 7},
        {0, 8},
        {0, 11},
        {0, 12},
        {0, 63},
        {0, 66},
        {3, 10},
        {4, 19},
        {5, 5},
        {7, 9},
    };
    for (const auto& range : ranges) {
        const int from = range.first;
        const int to = range.second;
        for (int mask_variant = 0; mask_variant < 4; mask_variant++) {
            std::vector<std::uintptr_t> masks(static_cast<std::size_t>(to) + 8, 0);
            std::uint64_t state = 0xB5297A4D6A09E667ULL ^ static_cast<std::uint64_t>(from * 131 + to * 17 + mask_variant);
            for (int row = 0; row <= to; row++) {
                state = state * 6364136223846793005ULL + 1442695040888963407ULL;
                if (mask_variant == 0) masks[static_cast<std::size_t>(row)] = state;
                if (mask_variant == 1 && row % 3 != 0) masks[static_cast<std::size_t>(row)] = state | 1;
                if (mask_variant == 2) masks[static_cast<std::size_t>(row)] = row % 2 == 0 ? 0x5555555555555555ULL : 0;
                if (mask_variant == 3) masks[static_cast<std::size_t>(row)] = 0;
            }

            std::size_t total_slots = 0;
            for (int row = from; row <= to; row++) total_slots += static_cast<std::size_t>(row) + 1;
            std::vector<std::uint32_t> storage(guard + total_slots + guard);
            for (std::size_t i = 0; i < storage.size(); i++) {
                storage[i] = static_cast<std::uint32_t>((i % 29 + 1) * 0x01010101U);
            }
            std::vector<std::uint32_t> expected = storage;

            std::size_t cursor = guard;
            for (int row = from; row <= to; row++) {
                const std::uint64_t row_word = static_cast<std::uint64_t>(masks[static_cast<std::size_t>(row)]);
                for (int col = 0; col <= row; col++) {
                    const std::uint64_t col_word = static_cast<std::uint64_t>(masks[static_cast<std::size_t>(col)]);
                    expected[cursor + static_cast<std::size_t>(col)] += reference_popcount(row_word & col_word);
                }
                cursor += static_cast<std::size_t>(row) + 1;
            }

            infra::accumulate_pair_missing_counts(from, to, masks.data(), storage.data() + guard);
            if (!check(storage == expected, "accumulate_pair_missing_counts differs from oracle or touched guards")) {
                return false;
            }
        }
    }
    return true;
}

} // namespace

int main() {
    if (!test_file_names()) return 1;
    if (!test_sample_table()) return 1;
    if (!test_pruning()) return 1;
    if (!test_subset()) return 1;
    if (!test_adjust_and_dosage_compensate()) return 1;
    if (!test_grm_builder_metal_subpopulation_edges()) return 1;
    if (!test_grm_builder_cpu_pinned_product()) return 1;
    if (!test_grm_builder_association_only()) return 1;
    if (!test_grm_builder_missing_masks()) return 1;
    if (!test_mask_count_kernels()) return 1;
    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_grm_modules_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = test_projection<float>(directory, "float", 2e-5) &&
                        test_projection<double>(directory, "double", 1e-6);
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
