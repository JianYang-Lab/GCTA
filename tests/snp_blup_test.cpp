#include "analysis/SNPBLUP.h"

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

template<typename Scalar>
bool checkEffects(const SNPBLUP::Matrix<Scalar> &actual, const double expected[2][2],
                  double tolerance, const char *label) {
    for(int i = 0; i < 2; i++) {
        for(int j = 0; j < 2; j++) {
            if(std::abs(actual(i, j) - expected[i][j]) >= tolerance) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actual(i, j) << " != " << expected[i][j] << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool checkOutput(const std::string &prefix, const double expected[2][2], double tolerance) {
    std::ifstream stream(prefix + ".snp.blp");
    std::ostringstream contents;
    contents << stream.rdbuf();
    stream.close();
    std::istringstream lines(contents.str());
    std::string line;
    int row = 0;
    while(std::getline(lines, line)) {
        if(!check(!line.empty() && line.back() == '\t', "BLUP output lost its trailing tab") ||
           !check(row < 2, "BLUP output has too many rows")) return false;
        std::istringstream fields(line);
        std::string snp;
        std::string allele;
        double first = 0.0;
        double second = 0.0;
        if(!check(static_cast<bool>(fields >> snp >> allele >> first >> second),
                  "BLUP output row is incomplete") ||
           !check(snp == "rs" + std::to_string(row) && allele == (row == 0 ? "A" : "G"),
                  "BLUP output SNP or allele differs") ||
           !check(std::abs(first - expected[row][0]) < tolerance &&
                  std::abs(second - expected[row][1]) < tolerance,
                  "BLUP output values differ")) return false;
        row++;
    }
    return check(row == 2, "BLUP output row count differs");
}

template<typename Scalar>
bool testPrecision(const std::filesystem::path &directory, const std::string &name,
                   double tolerance) {
    const std::vector<int> include{0, 1};
    const std::vector<int> keep{0, 1, 2, 3};
    const std::vector<double> hardMu{1.0, 0.0};
    const SNPBLUP::Input hardInput{include, keep, hardMu};
    const std::vector<std::vector<bool>> snp1{
        {false, false, true, true},
        {false, false, true, false},
    };
    const std::vector<std::vector<bool>> snp2{
        {false, true, true, false},
        {false, true, true, true},
    };
    SNPBLUP::Matrix<Scalar> genetic(4, 2);
    genetic << 1.0, 2.0, 2.0, 0.0, 3.0, -1.0, 4.0, 1.0;
    const SNPBLUP::Matrix<Scalar> hard = SNPBLUP::hardCalls(
        hardInput, snp1, snp2, {"A", "A"}, {"A", "G"}, genetic);
    const double hardExpected[2][2] = {{8.0 / 3.0, -4.0}, {0.0, 0.0}};
    if(!checkEffects(hard, hardExpected, tolerance, "hard-call BLUP")) return false;

    std::vector<std::vector<float>> genoDose{{0.0f, 1.0f}, {1.0f, 1.0f}, {2.0f, 1.0f}, {1.0f, 1.0f}};
    const std::vector<double> dosageMu{1.0, 1.0};
    const SNPBLUP::Input dosageInput{include, keep, dosageMu};
    const SNPBLUP::Matrix<Scalar> dosage = SNPBLUP::dosage(dosageInput, genoDose, genetic);
    const double dosageExpected[2][2] = {{1.5, -2.25}, {0.0, 0.0}};
    if(!checkEffects(dosage, dosageExpected, tolerance, "dosage BLUP")) return false;
    const double centeredExpected[4] = {-1.0, 0.0, 1.0, 0.0};
    for(int i = 0; i < 4; i++) {
        if(!check(genoDose[i][0] == centeredExpected[i] && genoDose[i][1] == 0.0f,
                  "dosage was not centered in place")) return false;
    }

    SNPBLUP::write(hard, include, {"rs0", "rs1"}, {"A", "G"}, (directory / (name + "_hard")).string());
    if(!checkOutput((directory / (name + "_hard")).string(), hardExpected, 2e-5)) return false;
    SNPBLUP::write(dosage, include, {"rs0", "rs1"}, {"A", "G"}, (directory / (name + "_dosage")).string());
    return checkOutput((directory / (name + "_dosage")).string(), dosageExpected, 2e-5);
}

}

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
        ("gcta_snp_blup_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = testPrecision<float>(directory, "float", 2e-5) &&
        testPrecision<double>(directory, "double", 1e-10);
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
