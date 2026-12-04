#include "analysis/ld/LDMax.h"
#include "analysis/ld/LDScore.h"

#include <Eigen/Dense>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool test_secondary_partitions() {
    const std::vector<int> include{0, 1, 2, 3, 4, 5};
    const std::vector<int> chromosomes{1, 1, 1, 1, 1, 1};
    const std::vector<int> positions{1000, 1001, 1002, 1003, 3000000, 3000001};
    const ld_score::MatrixReader reader = [](std::vector<int>& indices, bool) {
        Eigen::MatrixXf genotypes(20, indices.size());
        for (std::size_t column = 0; column < indices.size(); column++) {
            for (int row = 0; row < 20; row++) {
                genotypes(row, column) = static_cast<float>(((row + indices[column]) % 4) - 1.5);
            }
        }
        return genotypes;
    };
    const ld_score::Input input{include, chromosomes, positions, 20, false, reader};
    const ld_max::Partitions partitions = ld_max::partition(input, 1000, 100);
    if (!check(partitions.primary_ == std::vector<int>({0, 3, 4, 5}), "maximum LD primary partitions differ")) {
        return false;
    }
    if (!check(partitions.secondary_ == std::vector<int>({1, 2}), "maximum LD secondary partitions differ")) {
        return false;
    }
    if (!check(partitions.limits_ == std::vector<int>({3, 3}), "maximum LD secondary limits differ")) return false;

    const std::filesystem::path directory =
        std::filesystem::temp_directory_path() / "gcta_ld_max_secondary";
    std::filesystem::create_directories(directory);
    const std::string prefix = (directory / "secondary").string();
    ld_max::write<double>(input, 1000, 0.0, false, {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5"},
                          {1.0, 1.0, 1.0, 1.0, 1.0, 1.0}, prefix);

    std::ifstream output(prefix + ".max_rsq.ld");
    std::ostringstream contents;
    contents << output.rdbuf();
    output.close();
    std::istringstream stream(contents.str());
    std::string line;
    bool passed = check(static_cast<bool>(std::getline(stream, line)) &&
                            line == "SNP freq max_rsq max_snp multi_rsq multi_rsq_adj",
                        "maximum LD secondary header differs");
    int rows = 0;
    while (std::getline(stream, line)) {
        if (line.empty()) continue;
        rows++;
    }
    passed = check(rows == 6, "maximum LD secondary row count differs") && passed;
    std::filesystem::remove_all(directory);
    return passed;
}

} // namespace

int main() {
    if (!test_secondary_partitions()) return 1;
    std::cout << "LD max edge tests passed" << std::endl;
    return 0;
}
