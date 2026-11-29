#include "analysis/REMLDesign.h"

#include <Eigen/Dense>

#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

// Capture the logger's console stream so the design's informational messages
// can be compared exactly.
class CoutCapture {
public:
    CoutCapture() : saved_(std::cout.rdbuf(stream_.rdbuf())) {}
    ~CoutCapture() { std::cout.rdbuf(saved_); }
    std::string str() const { return stream_.str(); }

private:
    std::ostringstream stream_;
    std::streambuf *saved_;
};

template<typename Actual, typename Expected>
bool expectExact(const Actual &actual, const Expected &expected,
                 const std::string &label) {
    const Eigen::MatrixXd actualDouble = actual.template cast<double>();
    const Eigen::MatrixXd expectedDouble = expected.template cast<double>();
    if(actualDouble.rows() != expectedDouble.rows()
       || actualDouble.cols() != expectedDouble.cols()) {
        std::cerr << label << ": shape mismatch" << std::endl;
        return false;
    }
    for(int row = 0; row < actualDouble.rows(); row++) {
        for(int column = 0; column < actualDouble.cols(); column++) {
            if(actualDouble(row, column) == expectedDouble(row, column)) continue;
            std::cerr << label << ": mismatch at (" << row << ", " << column
                      << "): " << actualDouble(row, column) << " != "
                      << expectedDouble(row, column) << std::endl;
            return false;
        }
    }
    return true;
}

template<typename Scalar>
bool testCoefficientMatrix() {
    const std::vector<std::string> labels = {
        "gamma", "alpha", "beta", "alpha", "gamma", "beta", "alpha"};
    const Eigen::MatrixXd expected =
        (Eigen::MatrixXd(7, 3) <<
            0.0, 0.0, 1.0,
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            1.0, 0.0, 0.0,
            0.0, 0.0, 1.0,
            0.0, 1.0, 0.0,
            1.0, 0.0, 0.0).finished();
    const REMLDesign::Matrix<Scalar> coefficients =
        REMLDesign::coefficientMatrix<Scalar>(
            labels, "too many classes", "one class");
    return expectExact(coefficients, expected, "coefficient matrix");
}

template<typename Scalar>
bool testCombinedDesign() {
    const int sampleCount = 6;
    std::map<std::string, int> idMap;
    idMap["S3"] = 0;
    idMap["S1"] = 1;
    idMap["S5"] = 2;
    idMap["S2"] = 3;
    idMap["S4"] = 4;
    idMap["S6"] = 5;
    // Entries never referenced by a covariate file must not create rows.
    idMap["DECOY_A"] = 6;
    idMap["DECOY_B"] = 9;

    const std::vector<std::string> quantitativeIDs = {
        "S2", "S6", "S4", "S1", "S3", "S5"};
    const std::vector<std::vector<std::string>> quantitativeValues = {
        {"100.5", "1.25", "999.0"},
        {"600.5", "6.25", "999.0"},
        {"200.5", "2.25", "999.0"},
        {"300.5", "3.25", "999.0"},
        {"400.5", "4.25", "999.0"},
        {"500.5", "5.25", "999.0"}};

    // Three unsorted levels spread over six rows; the trailing field is a decoy
    // column because only one discrete covariate is declared. GHOST is absent
    // from idMap.
    const std::vector<std::string> discreteIDs = {
        "S5", "S3", "S1", "S4", "S2", "S6", "GHOST"};
    const std::vector<std::vector<std::string>> discreteValues = {
        {"zeta", "ignored"},
        {"mu", "ignored"},
        {"alpha", "ignored"},
        {"alpha", "ignored"},
        {"zeta", "ignored"},
        {"mu", "ignored"},
        {"omega", "ignored"}};

    // Levels alpha, mu, zeta in columns; the first sorted level is omitted.
    std::vector<REMLDesign::Matrix<Scalar>> environmentFactors(1);
    environmentFactors[0].resize(sampleCount, 3);
    environmentFactors[0] <<
        0.0, 1.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 0.0, 1.0,
        1.0, 0.0, 0.0,
        0.0, 0.0, 1.0,
        0.0, 1.0, 0.0;

    REMLDesign::Matrix<Scalar> quantitativeEnvironment(sampleCount, 2);
    quantitativeEnvironment <<
        0.5, 10.0,
        1.5, 20.0,
        2.5, 30.0,
        3.5, 40.0,
        4.5, 50.0,
        5.5, 60.0;

    REMLDesign::Design<Scalar> design;
    std::string console;
    {
        CoutCapture capture;
        design = REMLDesign::constructDesign<Scalar>(
            sampleCount, idMap, true, 2, quantitativeIDs, quantitativeValues,
            true, 1, discreteIDs, discreteValues, environmentFactors,
            quantitativeEnvironment);
        console = capture.str();
    }

    const std::string expectedConsole =
        "2 quantitative variable(s) included as covariate(s).\n"
        "1 discrete variable(s) included as covariate(s).\n";
    if(!check(console == expectedConsole, "combined design console differs")) {
        std::cerr << "  console was: " << console << std::endl;
        return false;
    }
    if(!check(design.columnCount == 9,
              "combined design column count is not 9")) return false;

    // Intercept, two quantitative columns, discrete mu/zeta, both qE columns,
    // then environment mu/zeta.
    const Eigen::MatrixXd expected =
        (Eigen::MatrixXd(6, 9) <<
            1.0, 400.5, 4.25, 1.0, 0.0, 0.5, 10.0, 1.0, 0.0,
            1.0, 300.5, 3.25, 0.0, 0.0, 1.5, 20.0, 0.0, 0.0,
            1.0, 500.5, 5.25, 0.0, 1.0, 2.5, 30.0, 0.0, 1.0,
            1.0, 100.5, 1.25, 0.0, 1.0, 3.5, 40.0, 0.0, 0.0,
            1.0, 200.5, 2.25, 0.0, 0.0, 4.5, 50.0, 0.0, 1.0,
            1.0, 600.5, 6.25, 1.0, 0.0, 5.5, 60.0, 1.0, 0.0).finished();
    if(!check(static_cast<int>(design.matrix.rows()) == expected.rows()
                  && static_cast<int>(design.matrix.cols()) == expected.cols(),
              "combined design shape differs")) return false;
    for(int column = 0; column < expected.cols(); column++) {
        std::ostringstream label;
        label << "combined design column " << column;
        if(!expectExact(design.matrix.col(column), expected.col(column),
                        label.str())) return false;
    }
    return true;
}

template<typename Scalar>
bool testDiscreteMissingID() {
    const int sampleCount = 6;
    std::map<std::string, int> idMap;
    idMap["A"] = 0;
    idMap["B"] = 1;
    idMap["C"] = 2;
    idMap["D"] = 3;
    idMap["E"] = 4;
    idMap["F"] = 5;
    idMap["DECOY"] = 9;

    // C has no covariate row, so its level is the default empty string. That
    // level sorts before "1" and "2" and becomes the omitted reference; a
    // non-empty placeholder would instead leave C out of the reference level.
    const std::vector<std::string> discreteIDs = {
        "A", "B", "D", "E", "F", "GHOST"};
    const std::vector<std::vector<std::string>> discreteValues = {
        {"2"}, {"1"}, {"2"}, {"1"}, {"2"}, {"1"}};

    REMLDesign::Design<Scalar> design;
    std::string console;
    {
        CoutCapture capture;
        design = REMLDesign::constructDesign<Scalar>(
            sampleCount, idMap, false, 0, {}, {}, true, 1, discreteIDs,
            discreteValues, {}, REMLDesign::Matrix<Scalar>());
        console = capture.str();
    }

    if(!check(console == "1 discrete variable(s) included as covariate(s).\n",
              "missing-ID design console differs")) return false;
    if(!check(design.columnCount == 3,
              "missing-ID design column count is not 3")) return false;

    const Eigen::MatrixXd expected =
        (Eigen::MatrixXd(6, 3) <<
            1.0, 0.0, 1.0,
            1.0, 1.0, 0.0,
            1.0, 0.0, 0.0,
            1.0, 0.0, 1.0,
            1.0, 1.0, 0.0,
            1.0, 0.0, 1.0).finished();
    for(int column = 0; column < expected.cols(); column++) {
        std::ostringstream label;
        label << "missing-ID design column " << column;
        if(!expectExact(design.matrix.col(column), expected.col(column),
                        label.str())) return false;
    }
    return true;
}

}

int main() {
    bool success = true;
    success = testCoefficientMatrix<float>() && success;
    success = testCoefficientMatrix<double>() && success;
    success = testCombinedDesign<float>() && success;
    success = testCombinedDesign<double>() && success;
    success = testDiscreteMissingID<float>() && success;
    success = testDiscreteMissingID<double>() && success;
    if(!success) {
        std::cerr << "analysis.reml_design failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_design passed" << std::endl;
    return 0;
}
