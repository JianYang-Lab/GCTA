#include "analysis/REMLEnvironment.h"

#include <Eigen/Dense>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

const int kSampleCount = 8;

template<typename Scalar>
using Matrix = REMLEnvironment::Matrix<Scalar>;

bool check(bool condition, const std::string &message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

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

std::string stripAnsi(std::string text) {
    std::string clean;
    for(std::size_t i = 0; i < text.size();) {
        if(text[i] == '\033' && i + 1 < text.size() && text[i + 1] == '[') {
            i += 2;
            while(i < text.size() && text[i] != 'm') i++;
            if(i < text.size()) i++;
            continue;
        }
        clean += text[i++];
    }
    return clean;
}

bool expectEqual(const std::string &actual, const std::string &expected,
                 const std::string &label) {
    if(actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected
              << "]\nactual:\n[" << actual << "]" << std::endl;
    return false;
}

long processId() {
#ifdef _WIN32
    return 0;
#else
    return static_cast<long>(getpid());
#endif
}

class TempDirectory {
public:
    TempDirectory() {
        const auto stamp = std::chrono::high_resolution_clock::now()
                               .time_since_epoch().count();
        path = std::filesystem::temp_directory_path()
            / ("gcta_reml_environment_test_" + std::to_string(stamp) + "_"
               + std::to_string(processId()));
        std::filesystem::create_directories(path);
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
    bool valid() const { return std::filesystem::is_directory(path); }

    std::filesystem::path path;
};

// Row numbers are deliberately not S1, S2, ... so a helper that trusted record
// order or id order would land on the wrong rows.
std::map<std::string, int> sampleRows() {
    std::map<std::string, int> rows;
    rows["S1"] = 5;
    rows["S2"] = 0;
    rows["S3"] = 7;
    rows["S4"] = 2;
    rows["S5"] = 1;
    rows["S6"] = 6;
    rows["S7"] = 3;
    rows["S8"] = 4;
    return rows;
}

std::vector<std::string> allSampleIds() {
    return {"S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8"};
}

struct Records {
    std::vector<std::string> quantitativeIds;
    std::vector<std::vector<std::string>> quantitativeValues;
    std::vector<std::string> categoricalIds;
    std::vector<std::vector<std::string>> categoricalValues;
};

// The quantitative records arrive permuted, GHOST has no row in sampleRows and
// must be skipped, and three values carry a numeric prefix that atof accepts.
// Every retained sample is covered so no uninitialized row is ever read.
//
// The categorical records cover seven of the eight samples: S3 has no record
// and therefore keeps the default empty level, while GHOST's level Z must not
// appear in the indicator matrix or the factor would exceed n / 2 classes.
Records fixtureRecords() {
    Records records;
    records.quantitativeIds = {
        "S7", "S1", "GHOST", "S5", "S3", "S8", "S2", "S6", "S4"};
    records.quantitativeValues = {
        {"1.5", "-2.5"},
        {"-0.5", "3.5"},
        {"99.0", "-99.0"},
        {"2.25var", "0.75"},
        {"-1.25abc", "-0.75"},
        {"0.25", "1.25e0junk"},
        {"3.0", "-1.0"},
        {"-3.5", "2.75"},
        {"0.5", "-3.0"}};
    records.categoricalIds = {
        "S6", "S2", "S8", "GHOST", "S1", "S4", "S7", "S5"};
    records.categoricalValues = {
        {"B"}, {"A"}, {"C"}, {"Z"}, {"B"}, {"A"}, {"C"}, {"A"}};
    return records;
}

template<typename Scalar>
REMLEnvironment::Factors<Scalar> alignedFactors(const Records &records,
                                                int quantitativeCount,
                                                int categoricalCount) {
    return REMLEnvironment::alignFactors<Scalar>(
        kSampleCount, sampleRows(), quantitativeCount > 0, quantitativeCount,
        records.quantitativeIds, records.quantitativeValues,
        categoricalCount > 0, categoricalCount, records.categoricalIds,
        records.categoricalValues);
}

// Symmetric, non-diagonal and distinct from the other base matrix. Every entry
// is a binary fraction so float and double arithmetic agree exactly.
template<typename Scalar>
Matrix<Scalar> baseA() {
    Matrix<Scalar> matrix(kSampleCount, kSampleCount);
    for(int i = 0; i < kSampleCount; i++) {
        for(int j = 0; j < kSampleCount; j++) {
            matrix(i, j) = static_cast<Scalar>(
                0.125 * (i + 1) * (j + 1) + (i == j ? 2.0 : 0.25));
        }
    }
    return matrix;
}

template<typename Scalar>
Matrix<Scalar> baseB() {
    Matrix<Scalar> matrix(kSampleCount, kSampleCount);
    for(int i = 0; i < kSampleCount; i++) {
        for(int j = 0; j < kSampleCount; j++) {
            matrix(i, j) = static_cast<Scalar>(
                -0.0625 * (i + 1) * (j + 1) + (i == j ? 3.5 : 0.5));
        }
    }
    return matrix;
}

template<typename Scalar>
Matrix<Scalar> residualMatrix() {
    Matrix<Scalar> matrix = Matrix<Scalar>::Zero(kSampleCount, kSampleCount);
    for(int i = 0; i < kSampleCount; i++) {
        matrix(i, i) = static_cast<Scalar>(4.0 - 0.25 * i);
    }
    return matrix;
}

template<typename Scalar>
bool expectInteraction(const Matrix<Scalar> &actual,
                       const Matrix<Scalar> &base,
                       const std::vector<Scalar> &factor,
                       const std::string &label) {
    bool ok = check(actual.rows() == kSampleCount
                        && actual.cols() == kSampleCount,
                    label + " shape differs");
    for(int i = 0; i < kSampleCount; i++) {
        for(int j = 0; j < kSampleCount; j++) {
            const Scalar expected =
                base(i, j) * static_cast<Scalar>(factor[i] * factor[j]);
            if(actual(i, j) == expected) continue;
            ok = check(false, label + " entry (" + std::to_string(i) + ","
                                  + std::to_string(j) + ") is "
                                  + std::to_string(actual(i, j))
                                  + ", expected "
                                  + std::to_string(expected));
        }
    }
    return ok;
}

// The categorical interaction uses the full indicator matrix, so entry (i, j)
// is the base value times the dot product of rows i and j, which is one only
// when both samples share a level.
template<typename Scalar>
bool expectCategoricalInteraction(const Matrix<Scalar> &actual,
                                  const Matrix<Scalar> &base,
                                  const Matrix<Scalar> &indicator,
                                  const std::string &label) {
    bool ok = check(actual.rows() == kSampleCount
                        && actual.cols() == kSampleCount,
                    label + " shape differs");
    for(int i = 0; i < kSampleCount; i++) {
        for(int j = 0; j < kSampleCount; j++) {
            Scalar shared = 0;
            for(int level = 0; level < indicator.cols(); level++) {
                shared += indicator(i, level) * indicator(j, level);
            }
            const Scalar expected = base(i, j) * shared;
            if(actual(i, j) == expected) continue;
            ok = check(false, label + " entry (" + std::to_string(i) + ","
                                  + std::to_string(j) + ") is "
                                  + std::to_string(actual(i, j))
                                  + ", expected "
                                  + std::to_string(expected));
        }
    }
    return ok;
}

template<typename Scalar>
Matrix<Scalar> expectedIndicator() {
    Matrix<Scalar> indicator = Matrix<Scalar>::Zero(kSampleCount, 4);
    indicator(0, 1) = static_cast<Scalar>(1);
    indicator(1, 1) = static_cast<Scalar>(1);
    indicator(2, 1) = static_cast<Scalar>(1);
    indicator(3, 3) = static_cast<Scalar>(1);
    indicator(4, 3) = static_cast<Scalar>(1);
    indicator(5, 2) = static_cast<Scalar>(1);
    indicator(6, 2) = static_cast<Scalar>(1);
    indicator(7, 0) = static_cast<Scalar>(1);
    return indicator;
}

template<typename Scalar>
std::vector<Scalar> expectedQuantitative(int column) {
    const double values[kSampleCount][2] = {
        {3.0, -1.0},
        {2.25, 0.75},
        {0.5, -3.0},
        {1.5, -2.5},
        {0.25, 1.25},
        {-0.5, 3.5},
        {-3.5, 2.75},
        {-1.25, -0.75}};
    std::vector<Scalar> factor(kSampleCount);
    for(int i = 0; i < kSampleCount; i++) {
        factor[i] = static_cast<Scalar>(values[i][column]);
    }
    return factor;
}

template<typename Scalar>
bool testFactors() {
    const REMLEnvironment::Factors<Scalar> factors =
        alignedFactors<Scalar>(fixtureRecords(), 2, 1);

    const Eigen::MatrixXd expectedQuantitativeMatrix =
        (Eigen::MatrixXd(8, 2) <<
            3.0, -1.0,
            2.25, 0.75,
            0.5, -3.0,
            1.5, -2.5,
            0.25, 1.25,
            -0.5, 3.5,
            -3.5, 2.75,
            -1.25, -0.75).finished();
    if(!expectExact(factors.quantitative, expectedQuantitativeMatrix,
                    "quantitative factors")) return false;

    // Sorted levels are "", "A", "B", "C"; the full indicator matrix keeps the
    // empty reference level that REMLDesign drops later.
    if(!check(factors.categorical.size() == 1,
              "categorical factor count differs")) return false;
    return expectExact(factors.categorical[0], expectedIndicator<Scalar>(),
                       "categorical factors");
}

template<typename Scalar>
bool testInteractions() {
    const REMLEnvironment::Factors<Scalar> factors =
        alignedFactors<Scalar>(fixtureRecords(), 2, 1);
    const Matrix<Scalar> matrixA = baseA<Scalar>();
    const Matrix<Scalar> matrixB = baseB<Scalar>();
    const Matrix<Scalar> residual = residualMatrix<Scalar>();

    std::vector<Matrix<Scalar>> components(9);
    components[0] = matrixA;
    components[1] = matrixB;
    components[8] = residual;
    REMLEnvironment::appendInteractions<Scalar>(components, 2, factors);

    if(!check(components.size() == 9, "component count differs")) return false;

    const std::vector<Scalar> quantitative0 = expectedQuantitative<Scalar>(0);
    const std::vector<Scalar> quantitative1 = expectedQuantitative<Scalar>(1);
    const Matrix<Scalar> indicator = expectedIndicator<Scalar>();

    bool ok = true;
    ok = expectExact(components[0], matrixA, "base GRM 0") && ok;
    ok = expectExact(components[1], matrixB, "base GRM 1") && ok;
    ok = expectInteraction(components[2], matrixA, quantitative0,
                           "qE 0 with GRM 0") && ok;
    ok = expectInteraction(components[3], matrixB, quantitative0,
                           "qE 0 with GRM 1") && ok;
    ok = expectInteraction(components[4], matrixA, quantitative1,
                           "qE 1 with GRM 0") && ok;
    ok = expectInteraction(components[5], matrixB, quantitative1,
                           "qE 1 with GRM 1") && ok;
    ok = expectCategoricalInteraction(components[6], matrixA, indicator,
                                      "categorical with GRM 0") && ok;
    ok = expectCategoricalInteraction(components[7], matrixB, indicator,
                                      "categorical with GRM 1") && ok;
    ok = expectExact(components[8], residual, "residual") && ok;
    return ok;
}

template<typename Scalar>
bool testZeroGrm() {
    const REMLEnvironment::Factors<Scalar> factors =
        alignedFactors<Scalar>(fixtureRecords(), 2, 1);
    const Matrix<Scalar> residual = residualMatrix<Scalar>();

    std::vector<Matrix<Scalar>> components(1);
    components[0] = residual;
    REMLEnvironment::appendInteractions<Scalar>(components, 0, factors);

    bool ok = check(components.size() == 1,
                    "zero-GRM component count differs");
    ok = expectExact(components[0], residual, "zero-GRM residual") && ok;
    ok = check(factors.quantitative.rows() == kSampleCount
                   && factors.quantitative.cols() == 2,
               "zero-GRM quantitative factors differ") && ok;
    return check(factors.categorical.size() == 1,
                 "zero-GRM categorical factors differ") && ok;
}

bool expectIndices(const std::vector<int> &actual,
                   const std::vector<int> &expected,
                   const std::string &label) {
    if(actual == expected) return true;
    std::cerr << label << " differs: expected [";
    for(std::size_t i = 0; i < expected.size(); i++) {
        if(i > 0) std::cerr << ", ";
        std::cerr << expected[i];
    }
    std::cerr << "], actual [";
    for(std::size_t i = 0; i < actual.size(); i++) {
        if(i > 0) std::cerr << ", ";
        std::cerr << actual[i];
    }
    std::cerr << "]" << std::endl;
    return false;
}

// The expected vectors are literal: slot order is base GRMs, then each
// quantitative factor with the GRM index fastest, then each categorical
// factor, then the residual.
bool testComponentIndices() {
    bool ok = true;
    ok = expectIndices(REMLEnvironment::componentIndices(0, 0, 0), {0},
                       "component indices (0, 0, 0)") && ok;
    ok = expectIndices(REMLEnvironment::componentIndices(1, 0, 0), {0, 1},
                       "component indices (1, 0, 0)") && ok;
    ok = expectIndices(REMLEnvironment::componentIndices(2, 0, 0), {0, 1, 2},
                       "component indices (2, 0, 0)") && ok;
    ok = expectIndices(REMLEnvironment::componentIndices(2, 1, 1),
                       {0, 1, 2, 3, 4, 5, 6},
                       "component indices (2, 1, 1)") && ok;
    return ok;
}

#ifndef _WIN32
bool expectFatal(const std::filesystem::path &directory,
                 const std::function<void()> &action,
                 const std::string &expected, const std::string &label) {
    static int caseIndex = 0;
    const auto path = directory
        / ("fatal_" + std::to_string(processId()) + "_"
           + std::to_string(caseIndex++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    if(child < 0) return check(false, "could not fork " + label);
    if(child == 0) {
        if(!freopen(path.c_str(), "w", stdout)) _exit(2);
        action();
        _exit(0);
    }

    int status = 0;
    if(waitpid(child, &status, 0) != child) {
        return check(false, "could not wait for " + label);
    }
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)),
                               std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    if(!check(WIFEXITED(status) && WEXITSTATUS(status) != 0,
              label + " was accepted")) {
        return false;
    }
    return expectEqual(stripAnsi(contents), expected, label + " diagnostic");
}

template<typename Scalar>
bool testFatalCases(const std::filesystem::path &directory) {
    Records singleClass;
    singleClass.categoricalIds = allSampleIds();
    for(int i = 0; i < kSampleCount; i++) {
        singleClass.categoricalValues.push_back({"A"});
    }
    const std::string singleClassError =
        "Error: the 1th environmental factor has only one class.\n"
        "An error occurs, please check the options or data\n";
    if(!expectFatal(
           directory,
           [&]() {
               alignedFactors<Scalar>(singleClass, 0, 1);
           },
           singleClassError, "single-class factor")) {
        return false;
    }

    // The first factor is valid, so the index in the second factor's message
    // pins the 1-based numbering.
    Records secondSingleClass;
    secondSingleClass.categoricalIds = allSampleIds();
    for(int i = 0; i < kSampleCount; i++) {
        secondSingleClass.categoricalValues.push_back(
            {i % 2 == 0 ? "A" : "B", "C"});
    }
    const std::string secondSingleClassError =
        "Error: the 2th environmental factor has only one class.\n"
        "An error occurs, please check the options or data\n";
    if(!expectFatal(
           directory,
           [&]() {
               alignedFactors<Scalar>(secondSingleClass, 0, 2);
           },
           secondSingleClassError, "second single-class factor")) {
        return false;
    }

    Records tooMany;
    tooMany.categoricalIds = allSampleIds();
    const std::vector<std::string> fiveLevels = {
        "A", "B", "C", "D", "E", "A", "B", "C"};
    for(int i = 0; i < kSampleCount; i++) {
        tooMany.categoricalValues.push_back({fiveLevels[i]});
    }
    const std::string tooManyError =
        "Error: too many classes for the 1th environmental factor. \n"
        "Please make sure you input a discrete variable as the environmental factor.\n"
        "An error occurs, please check the options or data\n";
    return expectFatal(
        directory,
        [&]() {
            alignedFactors<Scalar>(tooMany, 0, 1);
        },
        tooManyError, "too many classes");
}
#endif

}

int main() {
    bool success = true;
    success = testComponentIndices() && success;
    success = testFactors<float>() && success;
    success = testFactors<double>() && success;
    success = testInteractions<float>() && success;
    success = testInteractions<double>() && success;
    success = testZeroGrm<float>() && success;
    success = testZeroGrm<double>() && success;
#ifndef _WIN32
    TempDirectory directory;
    if(!directory.valid()) {
        std::cerr << "could not create temporary directory" << std::endl;
        return 1;
    }
    success = testFatalCases<float>(directory.path) && success;
    success = testFatalCases<double>(directory.path) && success;
#endif
    if(!success) {
        std::cerr << "analysis.reml_environment failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_environment passed" << std::endl;
    return 0;
}
