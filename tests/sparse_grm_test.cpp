#include "analysis/grm/SparseGRM.h"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

} // namespace

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_sparse_grm_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const auto prefix = (directory / "relationship").string();
    const std::string id_file = prefix + ".grm.id";
    const std::string sparse_file = prefix + ".grm.sp";
    {
        std::ofstream ids(id_file);
        ids << "F1\tI1\nF1\tI0\n";
        std::ofstream sparse(sparse_file);
        sparse << "0 0 0.9\n"
                  "0 1 0.1\n"
                  "1 1 1.1\n"
                  "0 2 9.0\n"
                  "\n"
                  " \t \n"
                  "2 0 7.0\n"
                  "-1 0 8.0\n"
                  "0\n";
    }

    const std::vector<std::string> ids{"F1\tI0", "F1\tI1"};
    std::vector<uint32_t> remain;
    SpMat fam;
    read_sparse_grm(prefix, fam, ids, remain);
    if (!check(remain == std::vector<uint32_t>({0, 1}), "retained sample order differs") ||
        !check(fam.rows() == 2 && fam.cols() == 2 && fam.nonZeros() == 4,
               "sparse matrix dimensions differ")) return 1;
    const double expected[2][2] = {
        {1.1, 0.1},
        {0.1, 0.9},
    };
    for (int row = 0; row < 2; row++) {
        for (int column = 0; column < 2; column++) {
            if (!check(std::abs(fam.coeff(row, column) - expected[row][column]) < 1e-12,
                       "sparse matrix value or symmetry differs")) return 1;
        }
    }
    std::filesystem::remove_all(directory);
    return 0;
}
