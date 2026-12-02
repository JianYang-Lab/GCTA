#include "analysis/grm/GRMManipulation.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/grm/GRMPruning.h"
#include "analysis/pca/ProjectLoading.h"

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

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool testFileNames() {
    std::istringstream ordered("third.grm\nfirst.grm\nsecond.grm\n");
    if (!check(GRMMerge::readFileNames(ordered) ==
                   std::vector<std::string>({"third.grm", "first.grm", "second.grm"}),
               "GRM file name order differs")) return false;

    std::istringstream separated(" \talpha.grm \t\n\t beta.grm  \n");
    if (!check(GRMMerge::readFileNames(separated) ==
                   std::vector<std::string>({"alpha.grm", "beta.grm"}),
               "GRM file name tabs and spaces differ")) return false;

    std::istringstream emptyLines("\n\nalpha.grm\n\n");
    if (!check(GRMMerge::readFileNames(emptyLines) == std::vector<std::string>({"alpha.grm"}),
               "GRM file name raw empty lines differ")) return false;

    std::istringstream whitespaceOnly(" \t \n\t\n");
    if (!check(GRMMerge::readFileNames(whitespaceOnly).empty(),
               "GRM file name whitespace-only lines differ")) return false;

    std::istringstream multiple("alpha.grm\nbeta.grm gamma.grm\ndelta.grm,epsilon.grm\n"
                                "zeta.grm;eta.grm\n theta.grm\tiota.grm\nkappa.grm\n");
    if (!check(GRMMerge::readFileNames(multiple) ==
                   std::vector<std::string>({"alpha.grm", "kappa.grm"}),
               "GRM file name multi-token lines differ")) return false;

    std::istringstream separators(",alpha.grm;\n;beta.grm,\n");
    if (!check(GRMMerge::readFileNames(separators) ==
                   std::vector<std::string>({"alpha.grm", "beta.grm"}),
               "GRM file name leading and trailing separators differ")) return false;

    std::istringstream carriageReturns("\r\nalpha.grm\r\nbeta.grm\r\n");
    if (!check(GRMMerge::readFileNames(carriageReturns) ==
                   std::vector<std::string>({"alpha.grm", "beta.grm"}),
               "GRM file name CRLF handling differs")) return false;

    std::istringstream embeddedCarriageReturn("alpha.grm\rbeta.grm\n");
    if (!check(GRMMerge::readFileNames(embeddedCarriageReturn).empty(),
               "GRM file name embedded carriage return handling differs")) return false;

    std::istringstream outsidePool("alpha.grm\vbeta.grm\n\valpha.grm\v\n");
    if (!check(GRMMerge::readFileNames(outsidePool) == std::vector<std::string>({"alpha.grm"}),
               "GRM file name non-pool character handling differs")) return false;

    std::istringstream empty("");
    return check(GRMMerge::readFileNames(empty).empty(), "GRM file name empty input differs");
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
    if (!check(matrix.rows() == 2 && matrix.cols() == 2, "pruned matrix dimensions differ") ||
        !check(counts.rows() == 2 && counts.cols() == 2, "pruned count dimensions differ") ||
        !check(matrix(0, 0) == 3.0 && matrix(1, 0) == 0.0 && matrix(1, 1) == 4.0,
               "pruned matrix values differ") ||
        !check(counts(0, 0) == 8.0f && counts(1, 0) == 7.0f && counts(1, 1) == 9.0f,
               "pruned counts differ")) return false;

    matrix(1, 0) = 0.25;
    GRMPruning::apply(matrix, counts, {0, 1}, 0.5, false);
    return check(matrix(1, 0) == 0.0, "threshold-only pruning differs");
}

bool testSubset() {
    Eigen::MatrixXd matrix(4, 4);
    matrix << 1.5, 101.0, 102.0, 103.0,
        2.25, 2.5, 112.0, 113.0,
        3.25, 3.5, 3.75, 123.0,
        4.25, 4.5, 4.75, 5.0;
    const std::vector<int> keep{1, 3};
    const std::vector<int> expectedKeep(keep);
    GRMManipulation::subset(matrix, keep);
    if (!check(matrix.rows() == 2 && matrix.cols() == 2,
               "subset double matrix dimensions differ") ||
        !check(matrix(0, 0) == 2.5 && matrix(1, 0) == 4.5 && matrix(1, 1) == 5.0,
               "subset double matrix values differ") ||
        !check(keep == expectedKeep, "subset double keep order differs")) return false;

    Eigen::MatrixXf floatMatrix(4, 4);
    floatMatrix << 1.5f, 101.0f, 102.0f, 103.0f,
        2.25f, 2.5f, 112.0f, 113.0f,
        3.25f, 3.5f, 3.75f, 123.0f,
        4.25f, 4.5f, 4.75f, 5.0f;
    const std::vector<int> floatKeep{1, 3};
    const std::vector<int> expectedFloatKeep(floatKeep);
    GRMManipulation::subset(floatMatrix, floatKeep);
    return check(floatMatrix.rows() == 2 && floatMatrix.cols() == 2,
                 "subset float matrix dimensions differ") &&
           check(floatMatrix(0, 0) == 2.5f && floatMatrix(1, 0) == 4.5f &&
                     floatMatrix(1, 1) == 5.0f,
                 "subset float matrix values differ") &&
           check(floatKeep == expectedFloatKeep, "subset float keep order differs");
}

template <typename T>
bool testProjection(const std::filesystem::path& directory, const std::string& name,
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
        {0, 1, 2},
        snp1,
        snp2,
        include,
        {"rs0", "rs1"},
        {"A", "G"},
        {"G", "A"},
        referenceAlleles,
        {"F0", "F0", "F0"},
        {"I0", "I1", "I2"},
    };
    ProjectLoading::project<T>(loadingPrefix, outputPrefix, 2, input);

    if (!check(include == std::vector<int>({0, 1}), "projection include order differs") ||
        !check(referenceAlleles == std::vector<std::string>({"A", "G"}),
               "projection reference alleles differ")) return false;
    std::ifstream missing(outputPrefix + ".proj.missnp");
    std::ostringstream missingContents;
    missingContents << missing.rdbuf();
    if (!check(missingContents.str() == "rsMissing\n", "projection missing-SNP report differs")) return false;

    std::ifstream projected(outputPrefix + ".proj.eigenvec");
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

} // namespace

int main() {
    if (!testFileNames()) return 1;
    if (!testPruning()) return 1;
    if (!testSubset()) return 1;
    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_grm_modules_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = testProjection<float>(directory, "float", 2e-5) &&
                        testProjection<double>(directory, "double", 1e-6);
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
