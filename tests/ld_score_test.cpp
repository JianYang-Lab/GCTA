#include "analysis/ld/LDMultiScore.h"
#include "analysis/ld/LDScore.h"

#include <Eigen/Dense>

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool check_score_output(const std::string& prefix, double tolerance) {
    std::ifstream input(prefix + ".score.ld");
    std::ostringstream contents;
    contents << input.rdbuf();
    input.close();
    if (!check(contents.str().size() > 2 && contents.str().compare(contents.str().size() - 2, 2, "\n\n") == 0,
               "LD score output is missing its final blank line")) return false;
    std::istringstream stream(contents.str());
    std::string line;
    if (!check(static_cast<bool>(std::getline(stream, line)) &&
                   line == "SNP chr bp MAF mean_rsq snp_num max_rsq ldscore",
               "LD score header differs")) return false;
    const double expected[4][4] = {{1.0, 2.0, 1.0, 3.0}, {1.0, 2.0, 1.0, 3.0}, {1.0, 2.0, 1.0, 3.0}, {0.0, 0.0, 0.0, 1.0}};
    for (int i = 0; i < 4; i++) {
        std::string snp;
        int chromosome = 0;
        int position = 0;
        double maf = 0.0;
        double mean = 0.0;
        double count = 0.0;
        double maximum = 0.0;
        double score = 0.0;
        if (!check(static_cast<bool>(stream >> snp >> chromosome >> position >> maf >> mean >> count >> maximum >> score),
                   "LD score row is incomplete") ||
            !check(snp == "rs" + std::to_string(i) && chromosome == 1 && position == 1000 + i,
                   "LD score SNP metadata differs") ||
            !check(std::abs(maf - 0.5) < tolerance &&
                       std::abs(mean - expected[i][0]) < tolerance &&
                       std::abs(count - expected[i][1]) < tolerance &&
                       std::abs(maximum - expected[i][2]) < tolerance &&
                       std::abs(score - expected[i][3]) < tolerance,
                   "LD score values differ")) return false;
    }
    return true;
}

template <typename Scalar>
bool check_vector(const ld_score::Vector<Scalar>& actual, const std::vector<double>& expected,
                  double tolerance, const char* label) {
    if (!check(actual.size() == static_cast<int>(expected.size()), "LD vector size differs")) return false;
    const int num_values = static_cast<int>(actual.size());
    for (int i = 0; i < num_values; i++) {
        if (std::abs(actual[i] - expected[i]) >= tolerance) {
            std::cerr << label << " differs at " << i << ": " << actual[i] << " != " << expected[i] << std::endl;
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool test_small(const std::filesystem::path& directory, const std::string& name, double tolerance) {
    const std::vector<int> include{0, 1, 2, 3};
    const std::vector<int> chromosomes{1, 1, 1, 1};
    const std::vector<int> positions{1000, 1001, 1002, 1003};
    ld_score::MatrixReader reader = [](std::vector<int>& indices, bool) {
        Eigen::MatrixXf genotypes(4, indices.size());
        const double scale = std::sqrt(20.0);
        for (std::size_t column = 0; column < indices.size(); column++) {
            for (int row = 0; row < 4; row++) {
                if (indices[column] < 3) {
                    const double values[4] = {-3.0, -1.0, 1.0, 3.0};
                    genotypes(row, column) = values[row] / scale;
                } else {
                    const double values[4] = {0.5, -0.5, -0.5, 0.5};
                    genotypes(row, column) = values[row];
                }
            }
        }
        return genotypes;
    };
    const ld_score::Input input{include, chromosomes, positions, 4, false, reader};
    const ld_score::Partitions partitions = ld_score::partition(input, 1000);
    if (!check(partitions.primary_ == std::vector<int>({0, 3}) && partitions.secondary_.empty() &&
                   partitions.limits_.empty(),
               "small LD partitions differ")) return false;

    ld_score::write<Scalar>(input, 1000, 0.5, false, {"rs0", "rs1", "rs2", "rs3"},
                            {1.0, 1.0, 1.0, 1.0}, (directory / name).string());
    if (!check_score_output((directory / name).string(), 2e-5)) return false;

    ld_score::Vector<Scalar> mean = ld_score::Vector<Scalar>::Zero(4);
    ld_score::Vector<Scalar> count = ld_score::Vector<Scalar>::Zero(4);
    ld_score::Vector<Scalar> maximum = ld_score::Vector<Scalar>::Zero(4);
    ld_score::accumulate(input, partitions.primary_, partitions.limits_, mean, count, maximum, false, 0.5, false);
    ld_score::accumulate(input, partitions.primary_, {1, 1}, mean, count, maximum, true, 0.5, false);
    return check_vector(mean, {1.0, 1.0, 1.0, 0.0}, tolerance, "overlap mean") &&
           check_vector(count, {3.0, 3.0, 4.0, 0.0}, tolerance, "overlap count") &&
           check_vector(maximum, {1.0, 1.0, 1.0, 0.0}, tolerance, "overlap maximum");
}

template <typename Scalar>
bool test_large(double tolerance) {
    const int marker_count = 10001;
    const std::vector<int> include = [marker_count] {
        std::vector<int> values(marker_count);
        for (int i = 0; i < marker_count; i++) values[i] = i;
        return values;
    }();
    const std::vector<int> chromosomes(marker_count, 1);
    const std::vector<int> positions = include;
    ld_score::MatrixReader reader = [](std::vector<int>& indices, bool) {
        return Eigen::MatrixXf::Zero(4, indices.size());
    };
    const ld_score::Input input{include, chromosomes, positions, 4, true, reader};
    ld_score::Vector<Scalar> mean = ld_score::Vector<Scalar>::Zero(marker_count);
    ld_score::Vector<Scalar> count = ld_score::Vector<Scalar>::Zero(marker_count);
    ld_score::Vector<Scalar> maximum = ld_score::Vector<Scalar>::Zero(marker_count);
    const std::vector<int> points{0, marker_count - 1};
    ld_score::accumulate(input, points, {}, mean, count, maximum, false, 0.0, false);
    for (int index : {0, 4999, 5000, 10000}) {
        if (!check(std::abs(mean[index] + 0.5) < tolerance && std::abs(count[index] - 10000.0) < tolerance &&
                       std::abs(maximum[index]) < tolerance,
                   "large split first-pass values differ")) return false;
    }

    ld_score::accumulate(input, points, {5000, 5000}, mean, count, maximum, true, 0.0, false);
    for (int index : {0, 5000}) {
        if (!check(std::abs(mean[index] + 0.5) < tolerance && std::abs(count[index] - 15000.0) < tolerance &&
                       std::abs(maximum[index]) < tolerance,
                   "large split overlap values differ")) return false;
    }
    for (int index : {5001, 10000}) {
        if (!check(std::abs(mean[index] + 0.5) < tolerance && std::abs(count[index] - 15001.0) < tolerance &&
                       std::abs(maximum[index]) < tolerance,
                   "large split trailing overlap values differ")) return false;
    }
    return true;
}

bool check_multi_output(const std::string& prefix, double tolerance) {
    std::ifstream input(prefix + ".multi_score.ld");
    std::ostringstream contents;
    contents << input.rdbuf();
    input.close();
    if (!check(contents.str().size() > 2 && contents.str().compare(contents.str().size() - 2, 2, "\n\n") == 0,
               "multi-set LD output is missing its final blank line")) return false;
    std::istringstream stream(contents.str());
    std::string line;
    const std::string header = "SNP chr bp MAF mean_rsq_1 snp_num_1 max_rsq1 ldscore1 "
                               "mean_rsq_2 snp_num_2 max_rsq2 ldscore2 mean_rsq_3 snp_num_3 max_rsq3 ldscore3";
    if (!check(static_cast<bool>(std::getline(stream, line)) && line == header,
               "multi-set LD header differs")) return false;
    const double expected[3][4][3] = {
        {{1.0, 2.0, 1.0}, {1.0, 2.0, 1.0}, {1.0, 2.0, 1.0}, {0.0, 0.0, 0.0}},
        {{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}},
        {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}},
    };
    for (int i = 0; i < 4; i++) {
        if (!check(static_cast<bool>(std::getline(stream, line)), "multi-set LD row is missing")) return false;
        std::istringstream fields(line);
        std::vector<std::string> tokens;
        std::string token;
        while (fields >> token) tokens.push_back(token);
        if (!check(tokens.size() == 13, "multi-set LD row must not write declared ldscore columns") ||
            !check(tokens[0] == "rs" + std::to_string(i) && tokens[1] == "1" &&
                       tokens[2] == std::to_string(1000 + i) && std::abs(std::stod(tokens[3]) - 0.5) < tolerance,
                   "multi-set LD metadata differs")) return false;
        for (int set = 0; set < 3; set++) {
            for (int column = 0; column < 3; column++) {
                if (!check(std::abs(std::stod(tokens[4 + 3 * set + column]) - expected[set][i][column]) < tolerance,
                           "multi-set LD values differ")) return false;
            }
        }
    }
    return true;
}

template <typename Scalar>
bool test_small_multi(const std::filesystem::path& directory, const std::string& name, double tolerance) {
    const std::vector<int> include{0, 1, 2, 3};
    const std::vector<int> chromosomes{1, 1, 1, 1};
    const std::vector<int> positions{1000, 1001, 1002, 1003};
    ld_score::MatrixReader reader = [](std::vector<int>& indices, bool) {
        Eigen::MatrixXf genotypes(4, indices.size());
        const double scale = std::sqrt(20.0);
        for (std::size_t column = 0; column < indices.size(); column++) {
            for (int row = 0; row < 4; row++) {
                if (indices[column] < 3) {
                    const double values[4] = {-3.0, -1.0, 1.0, 3.0};
                    genotypes(row, column) = values[row] / scale;
                } else {
                    const double values[4] = {0.5, -0.5, -0.5, 0.5};
                    genotypes(row, column) = values[row];
                }
            }
        }
        return genotypes;
    };
    const ld_score::Input input{include, chromosomes, positions, 4, false, reader};
    const std::vector<std::vector<bool>> set_flags{
        {true, true, true, true},
        {false, false, true, true},
        {false, false, false, false},
    };
    ld_multi_score::write<Scalar>(input, 1000, 0.5, false, set_flags,
                                  {"rs0", "rs1", "rs2", "rs3"}, {1.0, 1.0, 1.0, 1.0},
                                  (directory / (name + "_multi")).string());
    if (!check_multi_output((directory / (name + "_multi")).string(), 2e-5)) return false;

    std::vector<ld_score::Vector<Scalar>> mean(3), count(3), maximum(3);
    for (int set = 0; set < 3; set++) {
        mean[set] = ld_score::Vector<Scalar>::Zero(4);
        count[set] = ld_score::Vector<Scalar>::Zero(4);
        maximum[set] = ld_score::Vector<Scalar>::Zero(4);
    }
    const std::vector<int> points{0, 3};
    ld_multi_score::accumulate(input, points, {}, set_flags, mean, count, maximum, false, 0.5, false);
    ld_multi_score::accumulate(input, points, {1, 1}, set_flags, mean, count, maximum, true, 0.5, false);
    return check_vector(mean[0], {1.0, 1.0, 1.0, 0.0}, tolerance, "multi all-set mean") &&
           check_vector(count[0], {3.0, 3.0, 4.0, 0.0}, tolerance, "multi all-set count") &&
           check_vector(maximum[0], {1.0, 1.0, 1.0, 0.0}, tolerance, "multi all-set maximum") &&
           check_vector(mean[1], {1.0, 1.0, 0.0, 0.0}, tolerance, "multi subset mean") &&
           check_vector(count[1], {2.0, 2.0, 0.0, 0.0}, tolerance, "multi subset count") &&
           check_vector(maximum[1], {1.0, 1.0, 0.0, 0.0}, tolerance, "multi subset maximum") &&
           check_vector(mean[2], {0.0, 0.0, 0.0, 0.0}, tolerance, "multi empty-set mean") &&
           check_vector(count[2], {0.0, 0.0, 0.0, 0.0}, tolerance, "multi empty-set count") &&
           check_vector(maximum[2], {0.0, 0.0, 0.0, 0.0}, tolerance, "multi empty-set maximum");
}

bool test_membership() {
    const std::vector<std::string> snp_names{"rs1", "rs2", "rs1", "rs3", "rs9"};
    const std::vector<int> include{2, 0, 1, 3};
    const std::vector<std::vector<std::string>> set_names{
        {"rs1", "rs2", "rs1", "missing"},
        {"rs9"},
        {},
        {"rs3", "rs3", "rs3"},
        {"rs2", "rs3", "rs1"},
    };
    const ld_multi_score::Membership membership = ld_multi_score::membership(snp_names, include, set_names);
    const std::vector<std::vector<bool>> expected_flags{
        {true, false, true, false},
        {false, false, false, false},
        {false, false, false, false},
        {false, false, false, true},
        {true, false, true, true},
    };
    const std::vector<int> expected_counts{3, 0, 0, 3, 3};
    if (!check(membership.set_flags_.size() == set_names.size() &&
                   membership.match_counts_.size() == set_names.size(),
               "membership set count differs")) return false;
    for (std::size_t i = 0; i < set_names.size(); i++) {
        if (!check(membership.set_flags_[i] == expected_flags[i],
                   "membership flags differ for duplicate names or set order")) return false;
        if (!check(membership.match_counts_[i] == expected_counts[i],
                   "membership counts differ for duplicate or unknown tokens")) return false;
    }

    const ld_multi_score::Membership empty = ld_multi_score::membership(snp_names, include, {});
    return check(empty.set_flags_.empty() && empty.match_counts_.empty(),
                 "empty set list produced membership");
}

template <typename Scalar>
bool test_large_multi(double tolerance) {
    const int marker_count = 10001;
    const std::vector<int> include = [marker_count] {
        std::vector<int> values(marker_count);
        for (int i = 0; i < marker_count; i++) values[i] = i;
        return values;
    }();
    const std::vector<int> chromosomes(marker_count, 1);
    const std::vector<int> positions = include;
    ld_score::MatrixReader reader = [](std::vector<int>& indices, bool) {
        return Eigen::MatrixXf::Zero(4, indices.size());
    };
    const ld_score::Input input{include, chromosomes, positions, 4, true, reader};
    std::vector<std::vector<bool>> set_flags(3, std::vector<bool>(marker_count, false));
    set_flags[0].assign(marker_count, true);
    set_flags[1][0] = set_flags[1][5000] = set_flags[1][10000] = true;
    std::vector<ld_score::Vector<Scalar>> mean(3), count(3), maximum(3);
    for (int set = 0; set < 3; set++) {
        mean[set] = ld_score::Vector<Scalar>::Zero(marker_count);
        count[set] = ld_score::Vector<Scalar>::Zero(marker_count);
        maximum[set] = ld_score::Vector<Scalar>::Zero(marker_count);
    }
    const std::vector<int> points{0, marker_count - 1};
    ld_multi_score::accumulate(input, points, {}, set_flags, mean, count, maximum, false, 0.0, false);
    for (int index : {0, 5000, 10000}) {
        if (!check(std::abs(mean[0][index] + 0.5) < tolerance && std::abs(count[0][index] - 10000.0) < tolerance &&
                       std::abs(maximum[0][index]) < tolerance &&
                       std::abs(mean[1][index] + 0.5) < tolerance && std::abs(count[1][index] - 2.0) < tolerance &&
                       std::abs(maximum[1][index]) < tolerance &&
                       std::abs(mean[2][index]) < tolerance && std::abs(count[2][index]) < tolerance &&
                       std::abs(maximum[2][index]) < tolerance,
                   "large multi split member values differ")) return false;
    }
    for (int index : {1, 5001, 9999}) {
        if (!check(std::abs(mean[1][index] + 0.5) < tolerance && std::abs(count[1][index] - 3.0) < tolerance &&
                       std::abs(maximum[1][index]) < tolerance,
                   "large multi split nonmember values differ")) return false;
    }

    ld_multi_score::accumulate(input, points, {5000, 5000}, set_flags, mean, count, maximum, true, 0.0, false);
    const double expected_all[2] = {15000.0, 15001.0};
    const double expected_subset[5] = {3.0, 4.0, 3.0, 5.0, 4.0};
    const int indices[5] = {0, 1, 5000, 5001, 10000};
    for (int i = 0; i < 5; i++) {
        const int index = indices[i];
        if (!check(std::abs(mean[0][index] + 0.5) < tolerance &&
                       std::abs(count[0][index] - expected_all[index <= 5000 ? 0 : 1]) < tolerance &&
                       std::abs(maximum[0][index]) < tolerance &&
                       std::abs(mean[1][index] + 0.5) < tolerance &&
                       std::abs(count[1][index] - expected_subset[i]) < tolerance &&
                       std::abs(maximum[1][index]) < tolerance &&
                       std::abs(mean[2][index]) < tolerance && std::abs(count[2][index]) < tolerance &&
                       std::abs(maximum[2][index]) < tolerance,
                   "large multi overlap values differ")) return false;
    }
    return true;
}

} // namespace

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_ld_score_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = test_small<float>(directory, "float", 2e-5) &&
                        test_small<double>(directory, "double", 1e-10) &&
                        test_large<float>(2e-5) && test_large<double>(1e-10) &&
                        test_small_multi<float>(directory, "float", 2e-5) &&
                        test_small_multi<double>(directory, "double", 1e-10) &&
                        test_large_multi<float>(2e-5) && test_large_multi<double>(1e-10) && test_membership();
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
