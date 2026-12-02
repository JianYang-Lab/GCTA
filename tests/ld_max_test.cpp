#include "analysis/ld/LDMax.h"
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

bool checkOutput(const std::string& prefix, double tolerance) {
    std::ifstream input(prefix + ".max_rsq.ld");
    std::ostringstream contents;
    contents << input.rdbuf();
    input.close();
    if (!check(contents.str().size() > 2 && contents.str().compare(contents.str().size() - 2, 2, "\n\n") == 0,
               "maximum LD output is missing its final blank line")) return false;
    std::istringstream stream(contents.str());
    std::string line;
    if (!check(static_cast<bool>(std::getline(stream, line)) &&
                   line == "SNP freq max_rsq max_snp multi_rsq multi_rsq_adj",
               "maximum LD header differs")) return false;
    const std::string maxSnps[4] = {"rs1", "rs0", "rs0", "rs0"};
    for (int i = 0; i < 4; i++) {
        if (!check(static_cast<bool>(std::getline(stream, line)), "maximum LD row is missing")) return false;
        std::istringstream fields(line);
        std::string snp;
        std::string maxSnp;
        double frequency = 0.0;
        double maximum = 0.0;
        double multi = 0.0;
        double adjusted = 0.0;
        if (!check(static_cast<bool>(fields >> snp >> frequency >> maximum >> maxSnp >> multi >> adjusted),
                   "maximum LD row is incomplete") ||
            !check(snp == "rs" + std::to_string(i) && maxSnp == maxSnps[i],
                   "maximum LD SNP pairing differs") ||
            !check(std::abs(frequency - 0.5) < tolerance &&
                       std::abs(maximum - (i < 3 ? 1.0 : 0.0)) < tolerance &&
                       std::abs(multi - (i < 3 ? 1.0 : 0.0)) < tolerance,
                   "maximum LD values differ")) return false;
        const double expectedAdjusted = i < 3 ? 1.0 : -2.0 / 17.0;
        if (std::abs(adjusted - expectedAdjusted) >= tolerance) {
            std::cerr << "maximum LD adjusted value differs at " << i << ": " << adjusted
                      << " != " << expectedAdjusted << std::endl;
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool testPrecision(const std::filesystem::path& directory, const std::string& name) {
    const std::vector<int> include{0, 1, 2, 3};
    const std::vector<int> chromosomes{1, 1, 1, 1};
    const std::vector<int> positions{1000, 1001, 1002, 1003};
    LDScore::MatrixReader reader = [](std::vector<int>& indices, bool) {
        Eigen::MatrixXf genotypes(20, indices.size());
        const double firstScale = 10.0;
        const double secondScale = std::sqrt(5.0);
        for (int column = 0; column < static_cast<int>(indices.size()); column++) {
            for (int row = 0; row < 20; row++) {
                if (indices[column] < 3) {
                    const double values[4] = {-3.0, -1.0, 1.0, 3.0};
                    genotypes(row, column) = values[row % 4] / firstScale;
                } else {
                    const double values[4] = {0.5, -0.5, -0.5, 0.5};
                    genotypes(row, column) = values[row % 4] / secondScale;
                }
            }
        }
        return genotypes;
    };
    const LDScore::Input input{include, chromosomes, positions, 20, false, reader};
    const LDMax::Partitions partitions = LDMax::partition(input, 1000, 6);
    if (!check(partitions.primary == std::vector<int>({0, 3}) && partitions.secondary.empty() &&
                   partitions.limits.empty(),
               "maximum LD partitions differ")) return false;
    LDMax::write<Scalar>(input, 1000, 0.0, false, {"rs0", "rs1", "rs2", "rs3"},
                         {1.0, 1.0, 1.0, 1.0}, (directory / name).string());
    return checkOutput((directory / name).string(), 2e-5);
}

} // namespace

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_ld_max_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = testPrecision<float>(directory, "float") && testPrecision<double>(directory, "double");
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
