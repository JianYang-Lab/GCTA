#include "analysis/grm/SparseGRM.h"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool write_sparse(const std::string& path, const std::string& contents) {
    std::ofstream output(path);
    output << contents;
    output.close();
    return check(static_cast<bool>(output), "could not write " + path);
}

bool expect_invalid_third_column(const std::filesystem::path& directory,
                                 const std::string& prefix,
                                 const std::vector<std::string>& ids,
                                 const std::string& contents,
                                 int line_number,
                                 const std::string& label) {
    if (!write_sparse(prefix + ".grm.sp", contents)) return false;
    static int case_index = 0;
    const auto output_path = directory /
                             ("fatal_" + std::to_string(getpid()) + "_" +
                              std::to_string(case_index++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        if (!freopen(output_path.c_str(), "w", stdout)) _exit(2);
        std::vector<uint32_t> remain;
        SpMat fam;
        read_sparse_grm(prefix, fam, ids, remain);
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) {
        return check(false, "could not wait for " + label);
    }
    std::ifstream input(output_path, std::ios::binary);
    const std::string output((std::istreambuf_iterator<char>(input)),
                             std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(output_path);
    if (!check(WIFEXITED(status) && WEXITSTATUS(status) != 0,
               label + " was accepted")) {
        return false;
    }
    const std::string expected =
        "the sparse GRM file [" + prefix + ".grm.sp], line " +
        std::to_string(line_number) +
        " has an invalid or missing value in the third column.";
    return check(output.find(expected) != std::string::npos,
                 label + " diagnostic differs: " + output);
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
    if (!write_sparse(sparse_file, "0 1 0\n")) return 1;
    SpMat zero_fam;
    std::vector<uint32_t> zero_remain;
    read_sparse_grm(prefix, zero_fam, ids, zero_remain);
    if (!check(zero_fam.rows() == 2 && zero_fam.cols() == 2 &&
                   zero_fam.nonZeros() == 2 && zero_fam.coeff(0, 1) == 0.0 &&
                   zero_fam.coeff(1, 0) == 0.0,
               "a valid zero relationship or its symmetric entry was rejected")) {
        return 1;
    }

    bool ok = expect_invalid_third_column(
        directory, prefix, ids, "0 0 0.9\n0 1\n", 2, "missing third column");
    ok = expect_invalid_third_column(
             directory, prefix, ids, "0 0 0.9\n0 1 not-a-number\n", 2,
             "non-numeric third column") &&
         ok;
    std::filesystem::remove_all(directory);
    return ok ? 0 : 1;
}
