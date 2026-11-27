#include "analysis/LDScore.h"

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

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool checkScoreOutput(const std::string &prefix, double tolerance) {
    std::ifstream input(prefix + ".score.ld");
    std::ostringstream contents;
    contents << input.rdbuf();
    input.close();
    if(!check(contents.str().size() > 2 && contents.str().compare(contents.str().size() - 2, 2, "\n\n") == 0,
              "LD score output is missing its final blank line")) return false;
    std::istringstream stream(contents.str());
    std::string line;
    if(!check(static_cast<bool>(std::getline(stream, line)) &&
              line == "SNP chr bp MAF mean_rsq snp_num max_rsq ldscore",
              "LD score header differs")) return false;
    const double expected[4][4] = {{1.0, 2.0, 1.0, 3.0}, {1.0, 2.0, 1.0, 3.0},
                                   {1.0, 2.0, 1.0, 3.0}, {0.0, 0.0, 0.0, 1.0}};
    for(int i = 0; i < 4; i++) {
        std::string snp;
        int chromosome = 0;
        int position = 0;
        double maf = 0.0;
        double mean = 0.0;
        double count = 0.0;
        double maximum = 0.0;
        double score = 0.0;
        if(!check(static_cast<bool>(stream >> snp >> chromosome >> position >> maf >> mean >> count >> maximum >> score),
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

template<typename Scalar>
bool checkVector(const LDScore::Vector<Scalar> &actual, const std::vector<double> &expected,
                 double tolerance, const char *label) {
    if(!check(actual.size() == static_cast<int>(expected.size()), "LD vector size differs")) return false;
    for(int i = 0; i < actual.size(); i++) {
        if(std::abs(actual[i] - expected[i]) >= tolerance) {
            std::cerr << label << " differs at " << i << ": " << actual[i] << " != " << expected[i] << std::endl;
            return false;
        }
    }
    return true;
}

template<typename Scalar>
bool testSmall(const std::filesystem::path &directory, const std::string &name, double tolerance) {
    const std::vector<int> include{0, 1, 2, 3};
    const std::vector<int> chromosomes{1, 1, 1, 1};
    const std::vector<int> positions{1000, 1001, 1002, 1003};
    LDScore::MatrixReader reader = [](std::vector<int> &indices, bool) {
        Eigen::MatrixXf genotypes(4, indices.size());
        const double scale = std::sqrt(20.0);
        for(int column = 0; column < static_cast<int>(indices.size()); column++) {
            for(int row = 0; row < 4; row++) {
                if(indices[column] < 3) {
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
    if(!check(partitions.primary == std::vector<int>({0, 3}) && partitions.secondary.empty() &&
              partitions.limits.empty(), "small LD partitions differ")) return false;

    LDScore::write<Scalar>(input, 1000, 0.5, false, {"rs0", "rs1", "rs2", "rs3"},
                           {1.0, 1.0, 1.0, 1.0}, (directory / name).string());
    if(!checkScoreOutput((directory / name).string(), 2e-5)) return false;

    LDScore::Vector<Scalar> mean = LDScore::Vector<Scalar>::Zero(4);
    LDScore::Vector<Scalar> count = LDScore::Vector<Scalar>::Zero(4);
    LDScore::Vector<Scalar> maximum = LDScore::Vector<Scalar>::Zero(4);
    LDScore::accumulate(input, partitions.primary, partitions.limits, mean, count, maximum, false, 0.5, false);
    LDScore::accumulate(input, partitions.primary, {1, 1}, mean, count, maximum, true, 0.5, false);
    return checkVector(mean, {1.0, 1.0, 1.0, 0.0}, tolerance, "overlap mean") &&
        checkVector(count, {3.0, 3.0, 4.0, 0.0}, tolerance, "overlap count") &&
        checkVector(maximum, {1.0, 1.0, 1.0, 0.0}, tolerance, "overlap maximum");
}

template<typename Scalar>
bool testLarge(double tolerance) {
    const int markerCount = 10001;
    const std::vector<int> include = [markerCount] {
        std::vector<int> values(markerCount);
        for(int i = 0; i < markerCount; i++) values[i] = i;
        return values;
    }();
    const std::vector<int> chromosomes(markerCount, 1);
    const std::vector<int> positions = include;
    LDScore::MatrixReader reader = [](std::vector<int> &indices, bool) {
        return Eigen::MatrixXf::Zero(4, indices.size());
    };
    const LDScore::Input input{include, chromosomes, positions, 4, true, reader};
    LDScore::Vector<Scalar> mean = LDScore::Vector<Scalar>::Zero(markerCount);
    LDScore::Vector<Scalar> count = LDScore::Vector<Scalar>::Zero(markerCount);
    LDScore::Vector<Scalar> maximum = LDScore::Vector<Scalar>::Zero(markerCount);
    const std::vector<int> points{0, markerCount - 1};
    LDScore::accumulate(input, points, {}, mean, count, maximum, false, 0.0, false);
    for(int index : {0, 4999, 5000, 10000}) {
        if(!check(std::abs(mean[index] + 0.5) < tolerance && std::abs(count[index] - 10000.0) < tolerance &&
                  std::abs(maximum[index]) < tolerance, "large split first-pass values differ")) return false;
    }

    LDScore::accumulate(input, points, {5000, 5000}, mean, count, maximum, true, 0.0, false);
    for(int index : {0, 5000}) {
        if(!check(std::abs(mean[index] + 0.5) < tolerance && std::abs(count[index] - 15000.0) < tolerance &&
                  std::abs(maximum[index]) < tolerance, "large split overlap values differ")) return false;
    }
    for(int index : {5001, 10000}) {
        if(!check(std::abs(mean[index] + 0.5) < tolerance && std::abs(count[index] - 15001.0) < tolerance &&
                  std::abs(maximum[index]) < tolerance, "large split trailing overlap values differ")) return false;
    }
    return true;
}

}

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
        ("gcta_ld_score_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = testSmall<float>(directory, "float", 2e-5) &&
        testSmall<double>(directory, "double", 1e-10) &&
        testLarge<float>(2e-5) && testLarge<double>(1e-10);
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
