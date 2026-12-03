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

bool checkScoreOutput(const std::string& prefix, double tolerance) {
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
bool checkVector(const LDScore::Vector<Scalar>& actual, const std::vector<double>& expected,
                 double tolerance, const char* label) {
    if (!check(actual.size() == static_cast<int>(expected.size()), "LD vector size differs")) return false;
    const int numValues = static_cast<int>(actual.size());
    for (int i = 0; i < numValues; i++) {
        if (std::abs(actual[i] - expected[i]) >= tolerance) {
            std::cerr << label << " differs at " << i << ": " << actual[i] << " != " << expected[i] << std::endl;
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool testSmall(const std::filesystem::path& directory, const std::string& name, double tolerance) {
    const std::vector<int> include{0, 1, 2, 3};
    const std::vector<int> chromosomes{1, 1, 1, 1};
    const std::vector<int> positions{1000, 1001, 1002, 1003};
    LDScore::MatrixReader reader = [](std::vector<int>& indices, bool) {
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
    const LDScore::Input input{include, chromosomes, positions, 4, false, reader};
    const LDScore::Partitions partitions = LDScore::partition(input, 1000);
    if (!check(partitions.primary == std::vector<int>({0, 3}) && partitions.secondary.empty() &&
                   partitions.limits.empty(),
               "small LD partitions differ")) return false;

    LDScore::write<Scalar>(input, 1000, 0.5, false, {"rs0", "rs1", "rs2", "rs3"},
                           {1.0, 1.0, 1.0, 1.0}, (directory / name).string());
    if (!checkScoreOutput((directory / name).string(), 2e-5)) return false;

    LDScore::Vector<Scalar> mean = LDScore::Vector<Scalar>::Zero(4);
    LDScore::Vector<Scalar> count = LDScore::Vector<Scalar>::Zero(4);
    LDScore::Vector<Scalar> maximum = LDScore::Vector<Scalar>::Zero(4);
    LDScore::accumulate(input, partitions.primary, partitions.limits, mean, count, maximum, false, 0.5, false);
    LDScore::accumulate(input, partitions.primary, {1, 1}, mean, count, maximum, true, 0.5, false);
    return checkVector(mean, {1.0, 1.0, 1.0, 0.0}, tolerance, "overlap mean") &&
           checkVector(count, {3.0, 3.0, 4.0, 0.0}, tolerance, "overlap count") &&
           checkVector(maximum, {1.0, 1.0, 1.0, 0.0}, tolerance, "overlap maximum");
}

template <typename Scalar>
bool testLarge(double tolerance) {
    const int markerCount = 10001;
    const std::vector<int> include = [markerCount] {
        std::vector<int> values(markerCount);
        for (int i = 0; i < markerCount; i++) values[i] = i;
        return values;
    }();
    const std::vector<int> chromosomes(markerCount, 1);
    const std::vector<int> positions = include;
    LDScore::MatrixReader reader = [](std::vector<int>& indices, bool) {
        return Eigen::MatrixXf::Zero(4, indices.size());
    };
    const LDScore::Input input{include, chromosomes, positions, 4, true, reader};
    LDScore::Vector<Scalar> mean = LDScore::Vector<Scalar>::Zero(markerCount);
    LDScore::Vector<Scalar> count = LDScore::Vector<Scalar>::Zero(markerCount);
    LDScore::Vector<Scalar> maximum = LDScore::Vector<Scalar>::Zero(markerCount);
    const std::vector<int> points{0, markerCount - 1};
    LDScore::accumulate(input, points, {}, mean, count, maximum, false, 0.0, false);
    for (int index : {0, 4999, 5000, 10000}) {
        if (!check(std::abs(mean[index] + 0.5) < tolerance && std::abs(count[index] - 10000.0) < tolerance &&
                       std::abs(maximum[index]) < tolerance,
                   "large split first-pass values differ")) return false;
    }

    LDScore::accumulate(input, points, {5000, 5000}, mean, count, maximum, true, 0.0, false);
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

bool checkMultiOutput(const std::string& prefix, double tolerance) {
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
bool testSmallMulti(const std::filesystem::path& directory, const std::string& name, double tolerance) {
    const std::vector<int> include{0, 1, 2, 3};
    const std::vector<int> chromosomes{1, 1, 1, 1};
    const std::vector<int> positions{1000, 1001, 1002, 1003};
    LDScore::MatrixReader reader = [](std::vector<int>& indices, bool) {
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
    const LDScore::Input input{include, chromosomes, positions, 4, false, reader};
    const std::vector<std::vector<bool>> setFlags{
        {true, true, true, true},
        {false, false, true, true},
        {false, false, false, false},
    };
    LDMultiScore::write<Scalar>(input, 1000, 0.5, false, setFlags,
                                {"rs0", "rs1", "rs2", "rs3"}, {1.0, 1.0, 1.0, 1.0},
                                (directory / (name + "_multi")).string());
    if (!checkMultiOutput((directory / (name + "_multi")).string(), 2e-5)) return false;

    std::vector<LDScore::Vector<Scalar>> mean(3), count(3), maximum(3);
    for (int set = 0; set < 3; set++) {
        mean[set] = LDScore::Vector<Scalar>::Zero(4);
        count[set] = LDScore::Vector<Scalar>::Zero(4);
        maximum[set] = LDScore::Vector<Scalar>::Zero(4);
    }
    const std::vector<int> points{0, 3};
    LDMultiScore::accumulate(input, points, {}, setFlags, mean, count, maximum, false, 0.5, false);
    LDMultiScore::accumulate(input, points, {1, 1}, setFlags, mean, count, maximum, true, 0.5, false);
    return checkVector(mean[0], {1.0, 1.0, 1.0, 0.0}, tolerance, "multi all-set mean") &&
           checkVector(count[0], {3.0, 3.0, 4.0, 0.0}, tolerance, "multi all-set count") &&
           checkVector(maximum[0], {1.0, 1.0, 1.0, 0.0}, tolerance, "multi all-set maximum") &&
           checkVector(mean[1], {1.0, 1.0, 0.0, 0.0}, tolerance, "multi subset mean") &&
           checkVector(count[1], {2.0, 2.0, 0.0, 0.0}, tolerance, "multi subset count") &&
           checkVector(maximum[1], {1.0, 1.0, 0.0, 0.0}, tolerance, "multi subset maximum") &&
           checkVector(mean[2], {0.0, 0.0, 0.0, 0.0}, tolerance, "multi empty-set mean") &&
           checkVector(count[2], {0.0, 0.0, 0.0, 0.0}, tolerance, "multi empty-set count") &&
           checkVector(maximum[2], {0.0, 0.0, 0.0, 0.0}, tolerance, "multi empty-set maximum");
}

bool testMembership() {
    const std::vector<std::string> snpNames{"rs1", "rs2", "rs1", "rs3", "rs9"};
    const std::vector<int> include{2, 0, 1, 3};
    const std::vector<std::vector<std::string>> setNames{
        {"rs1", "rs2", "rs1", "missing"},
        {"rs9"},
        {},
        {"rs3", "rs3", "rs3"},
        {"rs2", "rs3", "rs1"},
    };
    const LDMultiScore::Membership membership = LDMultiScore::membership(snpNames, include, setNames);
    const std::vector<std::vector<bool>> expectedFlags{
        {true, false, true, false},
        {false, false, false, false},
        {false, false, false, false},
        {false, false, false, true},
        {true, false, true, true},
    };
    const std::vector<int> expectedCounts{3, 0, 0, 3, 3};
    if (!check(membership.setFlags.size() == setNames.size() &&
                   membership.matchCounts.size() == setNames.size(),
               "membership set count differs")) return false;
    for (std::size_t i = 0; i < setNames.size(); i++) {
        if (!check(membership.setFlags[i] == expectedFlags[i],
                   "membership flags differ for duplicate names or set order")) return false;
        if (!check(membership.matchCounts[i] == expectedCounts[i],
                   "membership counts differ for duplicate or unknown tokens")) return false;
    }

    const LDMultiScore::Membership empty = LDMultiScore::membership(snpNames, include, {});
    return check(empty.setFlags.empty() && empty.matchCounts.empty(),
                 "empty set list produced membership");
}

template <typename Scalar>
bool testLargeMulti(double tolerance) {
    const int markerCount = 10001;
    const std::vector<int> include = [markerCount] {
        std::vector<int> values(markerCount);
        for (int i = 0; i < markerCount; i++) values[i] = i;
        return values;
    }();
    const std::vector<int> chromosomes(markerCount, 1);
    const std::vector<int> positions = include;
    LDScore::MatrixReader reader = [](std::vector<int>& indices, bool) {
        return Eigen::MatrixXf::Zero(4, indices.size());
    };
    const LDScore::Input input{include, chromosomes, positions, 4, true, reader};
    std::vector<std::vector<bool>> setFlags(3, std::vector<bool>(markerCount, false));
    setFlags[0].assign(markerCount, true);
    setFlags[1][0] = setFlags[1][5000] = setFlags[1][10000] = true;
    std::vector<LDScore::Vector<Scalar>> mean(3), count(3), maximum(3);
    for (int set = 0; set < 3; set++) {
        mean[set] = LDScore::Vector<Scalar>::Zero(markerCount);
        count[set] = LDScore::Vector<Scalar>::Zero(markerCount);
        maximum[set] = LDScore::Vector<Scalar>::Zero(markerCount);
    }
    const std::vector<int> points{0, markerCount - 1};
    LDMultiScore::accumulate(input, points, {}, setFlags, mean, count, maximum, false, 0.0, false);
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

    LDMultiScore::accumulate(input, points, {5000, 5000}, setFlags, mean, count, maximum, true, 0.0, false);
    const double expectedAll[2] = {15000.0, 15001.0};
    const double expectedSubset[5] = {3.0, 4.0, 3.0, 5.0, 4.0};
    const int indices[5] = {0, 1, 5000, 5001, 10000};
    for (int i = 0; i < 5; i++) {
        const int index = indices[i];
        if (!check(std::abs(mean[0][index] + 0.5) < tolerance &&
                       std::abs(count[0][index] - expectedAll[index <= 5000 ? 0 : 1]) < tolerance &&
                       std::abs(maximum[0][index]) < tolerance &&
                       std::abs(mean[1][index] + 0.5) < tolerance &&
                       std::abs(count[1][index] - expectedSubset[i]) < tolerance &&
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
    const bool passed = testSmall<float>(directory, "float", 2e-5) &&
                        testSmall<double>(directory, "double", 1e-10) &&
                        testLarge<float>(2e-5) && testLarge<double>(1e-10) &&
                        testSmallMulti<float>(directory, "float", 2e-5) &&
                        testSmallMulti<double>(directory, "double", 1e-10) &&
                        testLargeMulti<float>(2e-5) && testLargeMulti<double>(1e-10) && testMembership();
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
