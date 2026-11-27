#include "analysis/GRMPruning.h"
#include "analysis/ProjectLoading.h"

#include <Eigen/Dense>

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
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

bool testPruning() {
    Eigen::MatrixXd matrix = Eigen::MatrixXd::Constant(4, 4, 2.0);
    matrix(1, 3) = 0.25;
    matrix(3, 3) = 3.0;
    matrix(1, 1) = 4.0;
    Eigen::MatrixXf counts = Eigen::MatrixXf::Constant(4, 4, 10.0f);
    counts(1, 3) = 7.0f;
    counts(3, 3) = 8.0f;
    counts(1, 1) = 9.0f;

    GRMPruning::apply(matrix, counts, {3, 1}, 0.5, true);
    if(!check(matrix.rows() == 2 && matrix.cols() == 2, "pruned matrix dimensions differ") ||
       !check(counts.rows() == 2 && counts.cols() == 2, "pruned count dimensions differ") ||
       !check(matrix(0, 0) == 3.0 && matrix(1, 0) == 0.0 && matrix(1, 1) == 4.0,
              "pruned matrix values differ") ||
       !check(counts(0, 0) == 8.0f && counts(1, 0) == 7.0f && counts(1, 1) == 9.0f,
              "pruned counts differ")) return false;

    matrix(1, 0) = 0.25;
    GRMPruning::apply(matrix, counts, {0, 1}, 0.5, false);
    return check(matrix(1, 0) == 0.0, "threshold-only pruning differs");
}

template<typename T>
bool testProjection(const std::filesystem::path &directory, const std::string &name,
                    double tolerance) {
    const std::string loadingPrefix = (directory / (name + "_weights")).string();
    const std::string outputPrefix = (directory / (name + "_projection")).string();
    {
        std::ofstream loading(loadingPrefix + ".pcl");
        loading << "SNP A1 A2 mu pc1_loading pc2_loading\n"
                   "rs0 A G 1.0 0.5 -0.25\n"
                   "rs1 G A 1.0 0.25 0.5\n"
                   "rsMissing A G 1.0 1.0 1.0\n";
    }

    std::vector<int> include{0, 1};
    std::vector<std::string> referenceAlleles{"A", "A"};
    const std::vector<std::vector<bool>> snp1{
        {true, true, false},
        {true, false, false},
    };
    const std::vector<std::vector<bool>> snp2{
        {true, false, false},
        {true, true, false},
    };
    const ProjectLoading::Input input{
        {0, 1, 2}, snp1, snp2, include, {"rs0", "rs1"}, {"A", "G"}, {"G", "A"},
        referenceAlleles, {"F0", "F0", "F0"}, {"I0", "I1", "I2"},
    };
    ProjectLoading::project<T>(loadingPrefix, outputPrefix, 2, input);

    if(!check(include == std::vector<int>({0, 1}), "projection include order differs") ||
       !check(referenceAlleles == std::vector<std::string>({"A", "G"}),
              "projection reference alleles differ")) return false;
    std::ifstream missing(outputPrefix + ".proj.missnp");
    std::ostringstream missingContents;
    missingContents << missing.rdbuf();
    if(!check(missingContents.str() == "rsMissing\n", "projection missing-SNP report differs")) return false;

    std::ifstream projected(outputPrefix + ".proj.eigenvec");
    const double scale = std::sqrt(2.0);
    const double expected[3][2] = {
        {0.75 * scale, 0.25 * scale},
        {0.0, 0.0},
        {-0.75 * scale, -0.25 * scale},
    };
    for(int sample = 0; sample < 3; sample++) {
        std::string family;
        std::string individual;
        double first = 0.0;
        double second = 0.0;
        if(!check(static_cast<bool>(projected >> family >> individual >> first >> second),
                  "projection output row is incomplete") ||
           !check(family == "F0" && individual == "I" + std::to_string(sample),
                  "projection output IDs differ")) return false;
        if(std::abs(first - expected[sample][0]) >= tolerance ||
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

}

int main() {
    if(!testPruning()) return 1;
    const auto directory = std::filesystem::temp_directory_path() /
        ("gcta_grm_modules_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = testProjection<float>(directory, "float", 2e-5) &&
        testProjection<double>(directory, "double", 1e-6);
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
