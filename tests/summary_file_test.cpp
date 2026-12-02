#include "data/io/SummaryFile.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <sstream>
#include <stdlib.h>
#include <string>
#include <sys/types.h>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool checkStrings(const std::vector<std::string>& actual,
                  const std::vector<std::string>& expected,
                  const std::string& label) {
    return check(actual == expected, label + " differ");
}

bool checkMap(const std::map<std::string, int>& actual,
              const std::map<std::string, int>& expected,
              const std::string& label) {
    return check(actual == expected, label + " differ");
}

bool checkInts(const std::vector<int>& actual,
               const std::vector<int>& expected,
               const std::string& label) {
    return check(actual == expected, label + " differ");
}

std::filesystem::path casePath(const std::string& name) {
    static int caseIndex = 0;
    return std::filesystem::temp_directory_path() /
           ("gcta_summary_freq_" + std::to_string(caseIndex++) + "_" + name);
}

std::string readFileBytes(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(input)),
                       std::istreambuf_iterator<char>());
}

std::vector<std::string> readTxt(const std::string& contents,
                                 std::map<std::string, int>& snpNameMap,
                                 double threshold,
                                 const std::string& filename = "summary.ma") {
    std::istringstream input(contents);
    return SummaryFile::readSnpListTxt(input, filename, snpNameMap, threshold);
}

std::vector<std::string> readGz(const std::string& contents,
                                std::map<std::string, int>& snpNameMap,
                                double threshold,
                                const std::string& filename = "summary.ma.gz") {
    std::istringstream input(contents);
    return SummaryFile::readSnpListGz(input, filename, snpNameMap, threshold);
}

template <typename Scalar>
struct SingleTraitColumns {
    std::vector<std::string> snpA1;
    std::vector<std::string> snpA2;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> snpFreq;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> snpB;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> snpSe;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> snpPval;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> snpN;
    std::vector<bool> snpFlag;
};

template <typename Scalar>
SingleTraitColumns<Scalar> makeSingleTraitColumns(int size) {
    SingleTraitColumns<Scalar> columns;
    for (int i = 0; i < size; i++) {
        columns.snpA1.push_back("a1-" + std::to_string(i));
        columns.snpA2.push_back("a2-" + std::to_string(i));
    }
    columns.snpFreq.resize(size);
    columns.snpB.resize(size);
    columns.snpSe.resize(size);
    columns.snpPval.resize(size);
    columns.snpN.resize(size);
    columns.snpFreq.setConstant(static_cast<Scalar>(-7));
    columns.snpB.setConstant(static_cast<Scalar>(-7));
    columns.snpSe.setConstant(static_cast<Scalar>(-7));
    columns.snpPval.setConstant(static_cast<Scalar>(-7));
    columns.snpN.setConstant(static_cast<Scalar>(-7));
    columns.snpFlag.assign(size, false);
    return columns;
}

template <typename Scalar>
double readSingleTxt(const std::string& contents,
                     const std::map<std::string, int>& idMap,
                     SingleTraitColumns<Scalar>& columns,
                     const std::string& filename = "summary.ma") {
    std::istringstream input(contents);
    return SummaryFile::readSingleTraitTxt<Scalar>(
        input, filename, idMap, columns.snpA1, columns.snpA2,
        columns.snpFreq, columns.snpB, columns.snpSe, columns.snpPval,
        columns.snpN, columns.snpFlag);
}

template <typename Scalar>
double readSingleGz(const std::string& contents,
                    const std::map<std::string, int>& idMap,
                    SingleTraitColumns<Scalar>& columns,
                    const std::string& filename = "summary.ma.gz") {
    std::istringstream input(contents);
    return SummaryFile::readSingleTraitGz<Scalar>(
        input, filename, idMap, columns.snpA1, columns.snpA2,
        columns.snpFreq, columns.snpB, columns.snpSe, columns.snpPval,
        columns.snpN, columns.snpFlag);
}

template <typename Scalar>
bool checkScalarColumn(const Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& actual,
                       const std::vector<double>& expected,
                       const std::string& label) {
    if (actual.size() != static_cast<Eigen::Index>(expected.size())) {
        return check(false, label + " size differs");
    }
    for (Eigen::Index i = 0; i < actual.size(); i++) {
        const std::size_t index = static_cast<std::size_t>(i);
        if (std::isnan(expected[index])) {
            if (!std::isnan(static_cast<double>(actual(i)))) {
                std::cerr << label << " at " << i << " should be NaN" << std::endl;
                return false;
            }
        } else if (actual(i) != static_cast<Scalar>(expected[index])) {
            std::cerr << label << " at " << i << ": " << actual(i)
                      << " != " << expected[index] << std::endl;
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool checkSingleTraitResult(const SingleTraitColumns<Scalar>& columns,
                            double actualMedian, double expectedMedian,
                            const std::vector<std::string>& expectedA1,
                            const std::vector<std::string>& expectedA2,
                            const std::vector<double>& expectedFreq,
                            const std::vector<double>& expectedB,
                            const std::vector<double>& expectedSe,
                            const std::vector<double>& expectedPval,
                            const std::vector<double>& expectedN,
                            const std::vector<bool>& expectedFlag,
                            const std::string& label) {
    bool ok = true;
    if (actualMedian != expectedMedian) {
        std::cerr << label << " median " << actualMedian
                  << " != " << expectedMedian << std::endl;
        ok = false;
    }
    ok = checkStrings(columns.snpA1, expectedA1, label + " A1") && ok;
    ok = checkStrings(columns.snpA2, expectedA2, label + " A2") && ok;
    ok = checkScalarColumn(columns.snpFreq, expectedFreq, label + " frequency") && ok;
    ok = checkScalarColumn(columns.snpB, expectedB, label + " b") && ok;
    ok = checkScalarColumn(columns.snpSe, expectedSe, label + " se") && ok;
    ok = checkScalarColumn(columns.snpPval, expectedPval, label + " p-value") && ok;
    ok = checkScalarColumn(columns.snpN, expectedN, label + " N") && ok;
    ok = check(columns.snpFlag == expectedFlag, label + " flag differs") && ok;
    return ok;
}

bool testInitMetaSnpMapOrder() {
    std::map<std::string, int> snpNameMap = {{"stale", 9}};
    std::vector<std::string> snpName = {"stale"};
    std::vector<int> remainSnp = {9};
    SummaryFile::initMetaSnpMap({"rs3", "rs1", "rs2"}, snpNameMap, snpName, remainSnp);

    return checkMap(snpNameMap, {{"rs3", 0}, {"rs1", 1}, {"rs2", 2}},
                    "init meta SNP map") &&
           checkInts(remainSnp, {0, 1, 2}, "init meta remaining SNPs") &&
           checkStrings(snpName, {"rs3", "rs1", "rs2"}, "init meta SNP names");
}

bool testInitMetaSnpMapEmpty() {
    std::map<std::string, int> snpNameMap = {{"stale", 9}};
    std::vector<std::string> snpName = {"stale"};
    std::vector<int> remainSnp = {9};
    SummaryFile::initMetaSnpMap({}, snpNameMap, snpName, remainSnp);

    return checkMap(snpNameMap, {}, "empty init meta SNP map") &&
           checkInts(remainSnp, {}, "empty init meta remaining SNPs") &&
           checkStrings(snpName, {}, "empty init meta SNP names");
}

bool testUpdateMetaSnpReorder() {
    std::map<std::string, int> snpNameMap = {{"stale", 9}};
    std::vector<std::string> snpName = {"rsA", "rsB", "rsC"};
    std::vector<int> snpRemain = {2, 0};
    SummaryFile::updateMetaSnp(snpNameMap, snpName, snpRemain);

    return checkStrings(snpName, {"rsC", "rsA"}, "update meta SNP names") &&
           checkInts(snpRemain, {0, 1}, "update meta remaining SNPs") &&
           checkMap(snpNameMap, {{"rsC", 0}, {"rsA", 1}}, "update meta SNP map");
}

bool testUpdateMetaSnpEmpty() {
    std::map<std::string, int> snpNameMap = {{"stale", 9}};
    std::vector<std::string> snpName;
    std::vector<int> snpRemain;
    SummaryFile::updateMetaSnp(snpNameMap, snpName, snpRemain);

    return checkStrings(snpName, {}, "empty update meta SNP names") &&
           checkInts(snpRemain, {}, "empty update meta remaining SNPs") &&
           checkMap(snpNameMap, {}, "empty update meta SNP map");
}

bool testUpdateMtcojoSnpRmStable() {
    std::map<std::string, int> snpIdMap = {{"rsA", 2}, {"rsB", 0}, {"rsC", 1}};
    std::vector<int> remainSnpIndx = {7, 8, 9};
    SummaryFile::updateMtcojoSnpRm({"rsB", "unknown"}, snpIdMap, remainSnpIndx);

    return checkMap(snpIdMap, {{"rsA", 2}, {"rsC", 1}}, "update MTCOJO SNP map") &&
           checkInts(remainSnpIndx, {1, 2}, "update MTCOJO remaining indices");
}

bool testUpdateMtcojoSnpRmEmpty() {
    std::map<std::string, int> emptyMap;
    std::vector<int> remainSnpIndx = {7};
    SummaryFile::updateMtcojoSnpRm({}, emptyMap, remainSnpIndx);
    bool ok = checkMap(emptyMap, {}, "empty update MTCOJO SNP map") &&
              checkInts(remainSnpIndx, {}, "empty update MTCOJO remaining indices");

    std::map<std::string, int> keptMap = {{"rsA", 0}, {"rsB", 1}};
    std::vector<int> keptIndices;
    SummaryFile::updateMtcojoSnpRm({}, keptMap, keptIndices);
    ok = checkMap(keptMap, {{"rsA", 0}, {"rsB", 1}}, "kept update MTCOJO SNP map") && ok;
    ok = checkInts(keptIndices, {0, 1}, "kept update MTCOJO remaining indices") && ok;
    return ok;
}

bool testTxtRows() {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100\n"
        "rs2 A G 0.2 0.2 0.3 0.5 100\n"
        "rs1 A G 0.1 0.2 0.3 0.001 100\n"
        "rs3 A G 0.3 0.2 0.3 0.2 100\n";
    std::map<std::string, int> snpNameMap = {{"rs0", 7}, {"rs2", 3}};
    const std::vector<std::string> snpList = readTxt(contents, snpNameMap, 0.05);

    return checkStrings(snpList, {"rs1", "rs2", "rs1", "rs3"}, "txt SNP list") &&
           checkMap(snpNameMap, {{"rs0", 7}, {"rs1", 2}, {"rs2", 3}}, "txt SNP map");
}

bool testTxtMissingValues() {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rsDot A G 0.1 0.2 0.3 . 100\n"
        "rsNA A G 0.1 0.2 0.3 NA 100\n"
        "rsNAN A G 0.1 0.2 0.3 NAN 100\n"
        "rsPrefix A G 0.1 0.2 0.3 0.02junk 100\n"
        "rsExponent A G 0.1 0.2 0.3 1e-3tail 100\n";
    std::map<std::string, int> snpNameMap;
    const std::vector<std::string> snpList = readTxt(contents, snpNameMap, 0.05);

    return checkStrings(snpList,
                        {"rsDot", "rsNA", "rsNAN", "rsPrefix", "rsExponent"},
                        "txt missing-value SNP list") &&
           checkMap(snpNameMap, {{"rsPrefix", 0}, {"rsExponent", 1}},
                    "txt missing-value SNP map");
}

bool testTxtHeaderOnly() {
    std::map<std::string, int> snpNameMap = {{"rs0", 4}};
    const std::vector<std::string> snpList =
        readTxt("SNP A1 A2 freq b se p N\n", snpNameMap, 0.05);

    return checkStrings(snpList, {}, "txt header-only SNP list") &&
           checkMap(snpNameMap, {{"rs0", 4}}, "txt header-only SNP map");
}

bool testGzRows() {
    const std::string contents =
        "SNP A1 A2 freq b se p N extra\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100 trailing\n"
        "rs2 A G 0.2 0.2 0.3 0.5 100 extra\n"
        "rs3 A G 0.3 0.2 0.3 0.001 100\n"
        "rs1 A G 0.1 0.2 0.3 0.0001 100\n"
        "rsDot A G 0.1 0.2 0.3 . 100\n";
    std::map<std::string, int> snpNameMap = {{"rs0", 7}};
    const std::vector<std::string> snpList = readGz(contents, snpNameMap, 0.05);

    return checkStrings(snpList, {"rs1", "rs2", "rs3", "rs1", "rsDot"},
                        "gz SNP list") &&
           checkMap(snpNameMap, {{"rs0", 7}, {"rs1", 1}, {"rs3", 2}},
                    "gz SNP map");
}

bool testGzSkipsUnterminatedFinalRow() {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100\n"
        "rs2 A G 0.2 0.2 0.3 0.02 100";
    std::map<std::string, int> snpNameMap;
    const std::vector<std::string> snpList = readGz(contents, snpNameMap, 0.05);

    return checkStrings(snpList, {"rs1"}, "gz unterminated SNP list") &&
           checkMap(snpNameMap, {{"rs1", 0}}, "gz unterminated SNP map");
}

bool testGzOverlongRowStopsSilently() {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100\n"
        "rs2 " +
        std::string(1200, 'x') + "\n"
                                 "rs3 A G 0.3 0.2 0.3 0.02 100\n";
    std::map<std::string, int> snpNameMap;
    const std::vector<std::string> snpList = readGz(contents, snpNameMap, 0.05);

    return checkStrings(snpList, {"rs1"}, "gz overlong SNP list") &&
           checkMap(snpNameMap, {{"rs1", 0}}, "gz overlong SNP map");
}

bool testGzHeaderOnly() {
    std::map<std::string, int> snpNameMap = {{"rs0", 4}};
    const std::vector<std::string> snpList =
        readGz("SNP A1 A2 freq b se p N\n", snpNameMap, 0.05);

    return checkStrings(snpList, {}, "gz header-only SNP list") &&
           checkMap(snpNameMap, {{"rs0", 4}}, "gz header-only SNP map");
}

template <typename Scalar>
bool testSingleTraitTxtKnownAndUnknown(const std::string& precision) {
    const std::string label = "single-trait txt known/unknown " + precision;
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 a g 0.25 0.5 0.125 0.01 64\n"
        "rs9 t c 0.75 0.2 0.1 0.02 10\n"
        "rs2 c t 0.5 0.25 0.25 0.03 32\n";
    const std::map<std::string, int> idMap = {{"rs1", 1}, {"rs2", 0}};
    auto columns = makeSingleTraitColumns<Scalar>(3);
    const double median = readSingleTxt(contents, idMap, columns);

    return checkSingleTraitResult(columns, median, 0.75,
                                  {"C", "A", "a1-2"}, {"T", "G", "a2-2"},
                                  {0.5, 0.25, -7}, {0.25, 0.5, -7},
                                  {0.25, 0.125, -7}, {0.03, 0.01, -7},
                                  {32, 64, -7}, {true, true, false}, label);
}

template <typename Scalar>
bool testSingleTraitGzKnownAndUnknown(const std::string& precision) {
    const std::string label = "single-trait gz known/unknown " + precision;
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 a g 0.25 0.5 0.125 0.01 64\n"
        "rs9\n"
        "rs2 c t 0.5 0.25 0.25 0.03 32\n";
    const std::map<std::string, int> idMap = {{"rs1", 1}, {"rs2", 0}};
    auto columns = makeSingleTraitColumns<Scalar>(3);
    const double median = readSingleGz(contents, idMap, columns);

    return checkSingleTraitResult(columns, median, 0.75,
                                  {"C", "A", "a1-2"}, {"T", "G", "a2-2"},
                                  {0.5, 0.25, -7}, {0.25, 0.5, -7},
                                  {0.25, 0.125, -7}, {0.03, 0.01, -7},
                                  {32, 64, -7}, {true, true, false}, label);
}

template <typename Scalar>
bool testSingleTraitMedians(const std::string& precision) {
    const std::string header = "SNP A1 A2 freq b se p N\n";
    const std::string row1 = "rs1 A G 0.25 0.5 0.125 0.01 64\n";
    const std::string row2 = "rs2 A G 0.5 0.25 0.25 0.03 32\n";
    const std::string row3 = "rs3 A G 0.125 0.5 0.0625 0.02 128\n";
    const std::map<std::string, int> idMap = {{"rs1", 0}, {"rs2", 1}, {"rs3", 2}};
    struct MedianCase {
        const char* name;
        std::string rows;
        double expected;
    };
    const MedianCase cases[] = {
        {"rs1", row1, 0.46875},
        {"rs2", row2, 1.03125},
        {"rs3", row3, 0.1640625},
        {"two", row1 + row2, 0.75},
        {"three", row1 + row2 + row3, 0.46875},
    };

    bool ok = true;
    for (const auto& medianCase : cases) {
        auto txtColumns = makeSingleTraitColumns<Scalar>(3);
        const double txtMedian = readSingleTxt(header + medianCase.rows, idMap, txtColumns);
        ok = check(txtMedian == medianCase.expected,
                   "single-trait txt " + std::string(medianCase.name) + " median " + precision + " differs") &&
             ok;

        auto gzColumns = makeSingleTraitColumns<Scalar>(3);
        const double gzMedian = readSingleGz(header + medianCase.rows, idMap, gzColumns);
        ok = check(gzMedian == medianCase.expected,
                   "single-trait gz " + std::string(medianCase.name) + " median " + precision + " differs") &&
             ok;
    }
    return ok;
}

template <typename Scalar>
bool testSingleTraitSentinels(const std::string& precision) {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.25 0.5 0.125 0.01 64\n"
        "rs2 A G NA 0.5 0.125 0.01 64\n"
        "rs3 A G 0.5 . 0.25 0.03 32\n"
        "rs4 A G 0.125 0.5 NAN 0.01 128\n"
        "rs5 A G 0.25 0.5 0.125 . 64\n"
        "rs6 A G . NA NAN . NA\n";
    const std::map<std::string, int> idMap = {
        {"rs1", 0}, {"rs2", 1}, {"rs3", 2}, {"rs4", 3}, {"rs5", 4}, {"rs6", 5}};
    const double nanValue = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> expectedFreq = {0.25, nanValue, 0.5, 0.125, 0.25, nanValue};
    const std::vector<double> expectedB = {0.5, 0.5, nanValue, 0.5, 0.5, nanValue};
    const std::vector<double> expectedSe = {0.125, 0.125, 0.25, nanValue, 0.125, nanValue};
    const std::vector<double> expectedPval = {0.01, 0.01, 0.03, 0.01, nanValue, nanValue};
    const std::vector<double> expectedN = {64, 64, 32, 128, 64, nanValue};
    const std::vector<std::string> expectedA1(6, "A");
    const std::vector<std::string> expectedA2(6, "G");
    const std::vector<bool> expectedFlag(6, true);

    bool ok = true;
    auto txtColumns = makeSingleTraitColumns<Scalar>(6);
    const double txtMedian = readSingleTxt(contents, idMap, txtColumns);
    ok = checkSingleTraitResult(txtColumns, txtMedian, 0.46875,
                                expectedA1, expectedA2, expectedFreq, expectedB,
                                expectedSe, expectedPval, expectedN, expectedFlag,
                                "single-trait txt sentinels " + precision) &&
         ok;

    auto gzColumns = makeSingleTraitColumns<Scalar>(6);
    const double gzMedian = readSingleGz(contents, idMap, gzColumns);
    ok = checkSingleTraitResult(gzColumns, gzMedian, 0.46875,
                                expectedA1, expectedA2, expectedFreq, expectedB,
                                expectedSe, expectedPval, expectedN, expectedFlag,
                                "single-trait gz sentinels " + precision) &&
         ok;
    return ok;
}

template <typename Scalar>
bool testSingleTraitGzTrailingColumns(const std::string& precision) {
    const std::string contents =
        "SNP A1 A2 freq b se p N extra\n"
        "rs1 A G 0.25 0.5 0.125 0.01 64 trailing\n"
        "rs2 A G 0.5 0.25 0.25 0.03 32\n";
    const std::map<std::string, int> idMap = {{"rs1", 0}, {"rs2", 1}};
    auto columns = makeSingleTraitColumns<Scalar>(2);
    const double median = readSingleGz(contents, idMap, columns);

    return checkSingleTraitResult(columns, median, 0.75,
                                  {"A", "A"}, {"G", "G"},
                                  {0.25, 0.5}, {0.5, 0.25},
                                  {0.125, 0.25}, {0.01, 0.03},
                                  {64, 32}, {true, true},
                                  "single-trait gz trailing columns " + precision);
}

template <typename Scalar>
bool testSingleTraitGzSkipsUnterminatedFinalRow(const std::string& precision) {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.25 0.5 0.125 0.01 64\n"
        "rs2 A G 0.5 0.25 0.25 0.03 32";
    const std::map<std::string, int> idMap = {{"rs1", 0}, {"rs2", 1}};
    auto columns = makeSingleTraitColumns<Scalar>(2);
    const double median = readSingleGz(contents, idMap, columns);

    return checkSingleTraitResult(columns, median, 0.46875,
                                  {"A", "a1-1"}, {"G", "a2-1"},
                                  {0.25, -7}, {0.5, -7},
                                  {0.125, -7}, {0.01, -7},
                                  {64, -7}, {true, false},
                                  "single-trait gz unterminated final row " + precision);
}

template <typename Scalar>
bool testSingleTraitGzOverlongRowStopsSilently(const std::string& precision) {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.25 0.5 0.125 0.01 64\n"
        "rs2 " +
        std::string(1200, 'x') + "\n"
                                 "rs3 A G 0.125 0.5 0.0625 0.02 128\n";
    const std::map<std::string, int> idMap = {{"rs1", 0}, {"rs2", 1}, {"rs3", 2}};
    auto columns = makeSingleTraitColumns<Scalar>(3);
    const double median = readSingleGz(contents, idMap, columns);

    return checkSingleTraitResult(columns, median, 0.46875,
                                  {"A", "a1-1", "a1-2"}, {"G", "a2-1", "a2-2"},
                                  {0.25, -7, -7}, {0.5, -7, -7},
                                  {0.125, -7, -7}, {0.01, -7, -7},
                                  {64, -7, -7}, {true, false, false},
                                  "single-trait gz overlong row " + precision);
}

template <typename Scalar>
bool testSingleTraitNoKnownSnps(const std::string& precision) {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs9 T C 0.75 0.2 0.1 0.02 10\n";
    const std::map<std::string, int> idMap = {{"rs1", 0}, {"rs2", 1}};
    const std::vector<std::string> expectedA1 = {"a1-0", "a1-1"};
    const std::vector<std::string> expectedA2 = {"a2-0", "a2-1"};
    const std::vector<double> expectedValues = {-7, -7};
    const std::vector<bool> expectedFlag = {false, false};

    bool ok = true;
    auto txtColumns = makeSingleTraitColumns<Scalar>(2);
    const double txtMedian = readSingleTxt(contents, idMap, txtColumns);
    ok = checkSingleTraitResult(txtColumns, txtMedian, 0.0,
                                expectedA1, expectedA2, expectedValues, expectedValues,
                                expectedValues, expectedValues, expectedValues, expectedFlag,
                                "single-trait txt no known SNPs " + precision) &&
         ok;

    auto gzColumns = makeSingleTraitColumns<Scalar>(2);
    const double gzMedian = readSingleGz(contents, idMap, gzColumns);
    ok = checkSingleTraitResult(gzColumns, gzMedian, 0.0,
                                expectedA1, expectedA2, expectedValues, expectedValues,
                                expectedValues, expectedValues, expectedValues, expectedFlag,
                                "single-trait gz no known SNPs " + precision) &&
         ok;
    return ok;
}

template <typename Scalar>
bool testSingleTraitReaders(const std::string& precision) {
    bool ok = true;
    ok = testSingleTraitTxtKnownAndUnknown<Scalar>(precision) && ok;
    ok = testSingleTraitGzKnownAndUnknown<Scalar>(precision) && ok;
    ok = testSingleTraitMedians<Scalar>(precision) && ok;
    ok = testSingleTraitSentinels<Scalar>(precision) && ok;
    ok = testSingleTraitGzTrailingColumns<Scalar>(precision) && ok;
    ok = testSingleTraitGzSkipsUnterminatedFinalRow<Scalar>(precision) && ok;
    ok = testSingleTraitGzOverlongRowStopsSilently<Scalar>(precision) && ok;
    ok = testSingleTraitNoKnownSnps<Scalar>(precision) && ok;
    return ok;
}

template <typename Scalar>
struct FreqOrderFixture {
    std::vector<std::string> names;
    std::map<std::string, int> snpNameMap;
    std::vector<double> refFreq;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> metaFreq;
    std::vector<int> remain;
    std::vector<std::vector<bool>> snpFlag;

    FreqOrderFixture()
        : refFreq(40, 0.5), metaFreq(40, 1),
          snpFlag(1, std::vector<bool>(40, true)) {
        for (int i = 0; i < 40; i++) {
            names.push_back("rs" + std::to_string(i));
            snpNameMap[names.back()] = i;
            metaFreq(i, 0) = static_cast<Scalar>(0.25);
        }
        // Binary-exact values keep the threshold comparison identical for
        // float and double: rs3 sits exactly on the threshold, rs13 exceeds
        // it through the summary value and rs21 only through the halved
        // reference value.
        metaFreq(3, 0) = static_cast<Scalar>(0.75);
        metaFreq(13, 0) = static_cast<Scalar>(0.875);
        metaFreq(21, 0) = static_cast<Scalar>(0.9375);
        refFreq[21] = 0.625;
        remain = {21, 3, 13};
        for (int i = 0; i < 40; i++) {
            if (i != 3 && i != 13 && i != 21) remain.push_back(i);
        }
    }

    std::vector<std::string> run(const std::string& outfileName) const {
        return SummaryFile::removeFreqDiffSnps<Scalar>(
            names, remain, snpNameMap, refFreq, metaFreq, snpFlag, 1, 0.5,
            outfileName);
    }
};

template <typename Scalar>
bool testFreqDiffExclusions(const std::string& precision) {
    const std::string label = "freq-diff exclusions " + precision;
    const Scalar nanValue = std::numeric_limits<Scalar>::quiet_NaN();
    bool ok = true;

    {
        Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> metaFreq(1, 1);
        metaFreq(0, 0) = static_cast<Scalar>(0.9);
        const std::filesystem::path outfile = casePath("freq-absent-reference");
        const auto result = SummaryFile::removeFreqDiffSnps<Scalar>(
            {"rsMiss"}, {0}, {}, {0.8}, metaFreq, {{true}}, 1, 0.45,
            outfile.string());
        ok = checkStrings(result, {}, label + " absent reference") && ok;
        ok = check(!std::filesystem::exists(outfile.string() + ".freq.badsnps"),
                   label + " absent reference wrote a file") &&
             ok;
    }

    {
        Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> metaFreq(2, 3);
        metaFreq(0, 0) = static_cast<Scalar>(0.2);
        metaFreq(0, 1) = static_cast<Scalar>(0.9);
        metaFreq(0, 2) = nanValue;
        metaFreq(1, 0) = static_cast<Scalar>(0.6);
        metaFreq(1, 1) = static_cast<Scalar>(0.9);
        metaFreq(1, 2) = nanValue;
        const std::filesystem::path outfile = casePath("freq-flags-nan");
        const auto result = SummaryFile::removeFreqDiffSnps<Scalar>(
            {"rsFlag", "rsSingle"}, {0, 1}, {{"rsFlag", 0}}, {0.2},
            metaFreq, {{true, true}, {false, false}, {true, true}}, 3, 0.11,
            outfile.string());
        ok = checkStrings(result, {}, label + " flags and NaN") && ok;
        ok = check(!std::filesystem::exists(outfile.string() + ".freq.badsnps"),
                   label + " flags and NaN wrote a file") &&
             ok;
    }

    return ok;
}

template <typename Scalar>
bool testFreqDiffThresholdOrder(const std::string& precision) {
    const std::string label = "freq-diff threshold order " + precision;
    const FreqOrderFixture<Scalar> fixture;
    const std::filesystem::path outfile = casePath("freq-threshold-order");
    const std::string badSnpFile = outfile.string() + ".freq.badsnps";
    const auto result = fixture.run(outfile.string());

    bool ok = checkStrings(result, {"rs21", "rs13"}, label + " result");
    ok = check(readFileBytes(badSnpFile) == "rs21\nrs13\n",
               label + " file bytes") &&
         ok;
    std::filesystem::remove(badSnpFile);
    return ok;
}

template <typename Scalar>
struct BadSnpFixture {
    std::vector<std::string> snpName;
    std::vector<int> snpRemain;
    std::vector<std::vector<bool>> snpFlag;
    std::vector<std::vector<std::string>> snpA1;
    std::vector<std::vector<std::string>> snpA2;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> snpFreq;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> snpB;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> snpSe;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> snpPval;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> snpN;
    std::map<std::string, int> plinkSnpNameMap;
    std::vector<std::string> snpRefA1;
    std::vector<std::string> snpRefA2;

    BadSnpFixture(const std::vector<std::string>& names, int npheno)
        : snpName(names), snpRemain(names.size()),
          snpFlag(npheno, std::vector<bool>(names.size(), false)),
          snpA1(npheno, std::vector<std::string>(names.size())),
          snpA2(npheno, std::vector<std::string>(names.size())),
          snpFreq(names.size(), npheno),
          snpB(names.size(), npheno),
          snpSe(names.size(), npheno),
          snpPval(names.size(), npheno),
          snpN(names.size(), npheno) {
        for (std::size_t i = 0; i < names.size(); i++)
            snpRemain[i] = static_cast<int>(i);
    }

    void set(int snp, int trait, const std::string& a1, const std::string& a2,
             double freq, double beta, double se, double pvalue, double sampleSize,
             bool flagged = true) {
        snpFlag[trait][snp] = flagged;
        snpA1[trait][snp] = a1;
        snpA2[trait][snp] = a2;
        snpFreq(snp, trait) = static_cast<Scalar>(freq);
        snpB(snp, trait) = static_cast<Scalar>(beta);
        snpSe(snp, trait) = static_cast<Scalar>(se);
        snpPval(snp, trait) = static_cast<Scalar>(pvalue);
        snpN(snp, trait) = static_cast<Scalar>(sampleSize);
    }

    std::vector<std::string> run(int ntarget, int ncovar,
                                 const std::string& outfileName) {
        return SummaryFile::removeBadSnps<Scalar>(
            snpName, snpRemain, snpFlag, snpA1, snpA2, snpFreq, snpB,
            snpSe, snpPval, snpN, plinkSnpNameMap, snpRefA1, snpRefA2,
            ntarget, ncovar, outfileName);
    }
};

template <typename Scalar>
bool testBadSnpReferenceAlignment(const std::string& precision) {
    const std::string label = "bad-snp reference alignment " + precision;
    BadSnpFixture<Scalar> fixture({"rsFlip"}, 1);
    fixture.set(0, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.plinkSnpNameMap = {{"rsFlip", 1}};
    fixture.snpRefA1 = {"C", "G"};
    fixture.snpRefA2 = {"T", "A"};
    const std::filesystem::path outfile = casePath("bad-snp-ref-align");
    const auto result = fixture.run(1, 0, outfile.string());

    bool ok = checkStrings(result, {}, label + " result");
    ok = check(fixture.snpB(0, 0) == static_cast<Scalar>(-0.5),
               label + " beta") &&
         ok;
    ok = check(fixture.snpFreq(0, 0) == static_cast<Scalar>(0.75),
               label + " frequency") &&
         ok;
    ok = check(fixture.snpA1[0][0] == "G" && fixture.snpA2[0][0] == "A",
               label + " alleles") &&
         ok;
    ok = check(!std::filesystem::exists(outfile.string() + ".badsnps"),
               label + " wrote a file") &&
         ok;
    return ok;
}

template <typename Scalar>
bool testBadSnpReferenceIndexZero(const std::string& precision) {
    const std::string label = "bad-snp reference index zero " + precision;
    BadSnpFixture<Scalar> fixture({"rsZero"}, 2);
    fixture.set(0, 0, "C", "T", 0.9, 0.3, 0.25, 0.04, 500, false);
    fixture.set(0, 1, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.plinkSnpNameMap = {{"rsZero", 0}};
    fixture.snpRefA1 = {"G"};
    fixture.snpRefA2 = {"A"};
    const std::filesystem::path outfile = casePath("bad-snp-ref-zero");
    const auto result = fixture.run(1, 1, outfile.string());

    bool ok = checkStrings(result, {}, label + " result");
    ok = check(fixture.snpB(0, 1) == static_cast<Scalar>(0.5),
               label + " beta") &&
         ok;
    ok = check(fixture.snpFreq(0, 1) == static_cast<Scalar>(0.25),
               label + " frequency") &&
         ok;
    ok = check(fixture.snpA1[1][0] == "A" && fixture.snpA2[1][0] == "G",
               label + " alleles") &&
         ok;
    ok = check(fixture.snpA1[0][0] == "A" && fixture.snpA2[0][0] == "G",
               label + " restored alleles") &&
         ok;
    ok = check(fixture.snpFreq(0, 0) == static_cast<Scalar>(0.25),
               label + " restored frequency") &&
         ok;
    ok = check(!std::filesystem::exists(outfile.string() + ".badsnps"),
               label + " wrote a file") &&
         ok;
    return ok;
}

template <typename Scalar>
bool testBadSnpMissingAndMultiallelic(const std::string& precision) {
    const std::string label = "bad-snp missing and multiallelic " + precision;
    const Scalar nanValue = std::numeric_limits<Scalar>::quiet_NaN();
    BadSnpFixture<Scalar> fixture(
        {"rsNanB", "rsNanSe", "rsNanPval", "rsNanN", "rsTinySe", "rsMulti"}, 1);
    fixture.set(0, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.snpB(0, 0) = nanValue;
    fixture.set(1, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.snpSe(1, 0) = nanValue;
    fixture.set(2, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.snpPval(2, 0) = nanValue;
    fixture.set(3, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.snpN(3, 0) = nanValue;
    fixture.set(4, 0, "A", "G", 0.25, 0.5, 5e-7, 0.01, 1000);
    fixture.set(5, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.plinkSnpNameMap = {{"rsMulti", 1}};
    fixture.snpRefA1 = {"C", "A"};
    fixture.snpRefA2 = {"T", "C"};
    const std::filesystem::path outfile = casePath("bad-snp-missing");
    const std::string badSnpFile = outfile.string() + ".badsnps";
    const auto result = fixture.run(1, 0, outfile.string());

    bool ok = checkStrings(result,
                           {"rsMulti", "rsNanB", "rsNanN", "rsNanPval",
                            "rsNanSe", "rsTinySe"},
                           label + " result");
    ok = check(readFileBytes(badSnpFile) ==
                   "rsNanB\nrsNanSe\nrsNanPval\nrsNanN\nrsTinySe\nrsMulti\n",
               label + " file bytes") &&
         ok;
    std::filesystem::remove(badSnpFile);
    return ok;
}

template <typename Scalar>
bool testBadSnpFirstTraitRestoration(const std::string& precision) {
    const std::string label = "bad-snp first trait restoration " + precision;
    BadSnpFixture<Scalar> fixture({"rsRestore"}, 3);
    fixture.set(0, 0, "C", "T", 0.9, 0.3, 0.25, 0.04, 500, false);
    fixture.set(0, 1, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.set(0, 2, "A", "G", 0.5, -0.25, 0.2, 0.02, 1000);
    const std::filesystem::path outfile = casePath("bad-snp-restore");
    const auto result = fixture.run(1, 2, outfile.string());

    bool ok = checkStrings(result, {}, label + " result");
    ok = check(fixture.snpA1[0][0] == "A" && fixture.snpA2[0][0] == "G",
               label + " alleles") &&
         ok;
    ok = check(fixture.snpFreq(0, 0) == static_cast<Scalar>(0.5),
               label + " frequency") &&
         ok;
    ok = check(fixture.snpB(0, 0) == static_cast<Scalar>(0.3),
               label + " beta untouched") &&
         ok;
    ok = check(fixture.snpA1[1][0] == "A" && fixture.snpA2[1][0] == "G",
               label + " first trait alleles") &&
         ok;
    ok = check(fixture.snpA1[2][0] == "A" && fixture.snpA2[2][0] == "G",
               label + " last trait alleles") &&
         ok;
    ok = check(!std::filesystem::exists(outfile.string() + ".badsnps"),
               label + " wrote a file") &&
         ok;
    return ok;
}

#ifndef _WIN32
std::string stripAnsi(std::string text) {
    std::string clean;
    for (std::size_t i = 0; i < text.size();) {
        if (text[i] == '\033' && i + 1 < text.size() && text[i + 1] == '[') {
            i += 2;
            while (i < text.size() && text[i] != 'm') i++;
            if (i < text.size()) i++;
            continue;
        }
        clean += text[i++];
    }
    return clean;
}

std::string txtFatal(const std::string& filename, int lineNumber) {
    return "Error: the GWAS summary data file [" + filename +
           "] should be in GCTA-COJO format, line " + std::to_string(lineNumber) + ".\n"
                                                                                   "An error occurs, please check the options or data\n";
}

std::string gzFatal(const std::string& filename, int lineNumber, const std::string& row) {
    return "Error: Failed to read [" + filename + "]. An error occurs in line " +
           std::to_string(lineNumber) + "," + row + "\n"
                                                    "An error occurs, please check the options or data\n";
}

bool expectExit(const std::function<void()>& action,
                const std::string& expected,
                const std::string& label,
                bool expectFailure) {
    static int caseIndex = 0;
    const auto path = std::filesystem::temp_directory_path() /
                      ("gcta_summary_file_" + std::to_string(getpid()) + "_" +
                       std::to_string(caseIndex++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        action();
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) return check(false, "could not wait for " + label);
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)),
                               std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    if (!check(WIFEXITED(status), label + " did not exit normally")) return false;
    const bool failed = WEXITSTATUS(status) != 0;
    if (failed != expectFailure) {
        return check(false, expectFailure ? label + " was accepted" : label + " failed");
    }
    if (stripAnsi(contents) == expected) return true;
    std::cerr << label << " diagnostic differs\nexpected:\n[" << expected
              << "]\nactual:\n[" << stripAnsi(contents) << "]" << std::endl;
    return false;
}

bool expectFatal(const std::function<void()>& action,
                 const std::string& expected,
                 const std::string& label) {
    return expectExit(action, expected, label, true);
}

bool expectSuccessOutput(const std::function<void()>& action,
                         const std::string& expected,
                         const std::string& label) {
    return expectExit(action, expected, label, false);
}

bool testFatalDuplicateMetaSnp() {
    return expectFatal([] {
        std::map<std::string, int> snpNameMap;
        std::vector<std::string> snpName;
        std::vector<int> remainSnp;
        SummaryFile::initMetaSnpMap({"rs1", "rs1"}, snpNameMap, snpName, remainSnp);
    },
                       "Error: Duplicated SNP ID found: rs1.\n"
                       "An error occurs, please check the options or data\n",
                       "duplicate meta SNP ID");
}

bool testFatalTxtRows() {
    bool ok = true;
    ok = expectFatal([] {
             std::map<std::string, int> snpNameMap;
             readTxt("SNP A1 A2 freq b se p N\nrs1 A G 0.1 0.2 0.3 100\n",
                     snpNameMap, 0.05);
         },
                     txtFatal("summary.ma", 2), "txt seven-field row") &&
         ok;
    ok = expectFatal([] {
             std::map<std::string, int> snpNameMap;
             readTxt("SNP A1 A2 freq b se p N\nrs1 A G 0.1 0.2 0.3 0.01 100 extra\n",
                     snpNameMap, 0.05);
         },
                     txtFatal("summary.ma", 2), "txt nine-field row") &&
         ok;
    ok = expectFatal([] {
             std::map<std::string, int> snpNameMap;
             readTxt("SNP A1 A2 freq b se p N extra\n", snpNameMap, 0.05);
         },
                     txtFatal("summary.ma", 1), "txt nine-field header") &&
         ok;
    return ok;
}

bool testFatalGzRows() {
    bool ok = true;
    ok = expectFatal([] {
             std::map<std::string, int> snpNameMap;
             readGz("SNP A1 A2 freq b se p N\nrs1 A G 0.1 0.2 0.3\n",
                    snpNameMap, 0.05);
         },
                     gzFatal("summary.ma.gz", 2, "rs1 A G 0.1 0.2 0.3"), "gz row missing p-value") &&
         ok;
    ok = expectFatal([] {
             std::map<std::string, int> snpNameMap;
             readGz("SNP A1 A2 freq b se p N\nrs1\n", snpNameMap, 0.05);
         },
                     gzFatal("summary.ma.gz", 2, "rs1"), "gz row missing five tokens") &&
         ok;
    return ok;
}

template <typename Scalar>
bool testFatalSingleTraitTxt(const std::string& precision) {
    bool ok = true;
    ok = expectFatal([] {
             const std::map<std::string, int> idMap = {{"rs1", 0}};
             auto columns = makeSingleTraitColumns<Scalar>(1);
             readSingleTxt<Scalar>(
                 "SNP A1 A2 freq b se p N\nrs1 A G 0.25 0.5 0.125 0.01\n",
                 idMap, columns);
         },
                     txtFatal("summary.ma", 2), "single-trait txt seven-field row " + precision) &&
         ok;
    ok = expectFatal([] {
             const std::map<std::string, int> idMap = {{"rs1", 0}};
             auto columns = makeSingleTraitColumns<Scalar>(1);
             readSingleTxt<Scalar>("SNP A1 A2 freq b se p N extra\n", idMap, columns);
         },
                     txtFatal("summary.ma", 1), "single-trait txt malformed header " + precision) &&
         ok;
    return ok;
}

template <typename Scalar>
bool testFatalSingleTraitGz(const std::string& precision) {
    bool ok = true;
    ok = expectFatal([] {
             const std::map<std::string, int> idMap = {{"rs1", 0}};
             auto columns = makeSingleTraitColumns<Scalar>(1);
             readSingleGz<Scalar>(
                 "SNP A1 A2 freq b se p N\nrs1 A G 0.25 0.5 0.125 0.01\n",
                 idMap, columns);
         },
                     gzFatal("summary.ma.gz", 2, "rs1 A G 0.25 0.5 0.125 0.01"), "single-trait gz missing numeric token " + precision) &&
         ok;
    return ok;
}

template <typename Scalar>
bool testFreqDiffQuiet(const std::string& precision) {
    const std::filesystem::path outfile = casePath("freq-empty");
    const std::string badSnpFile = outfile.string() + ".freq.badsnps";
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> metaFreq(1, 1);
    metaFreq(0, 0) = static_cast<Scalar>(0.3);
    const std::map<std::string, int> snpNameMap = {{"rsQuiet", 0}};
    const std::vector<double> refFreq = {0.5};
    const std::vector<std::vector<bool>> snpFlag = {{true}};

    bool ok = expectSuccessOutput([&] {
        SummaryFile::removeFreqDiffSnps<Scalar>(
            {"rsQuiet"}, {0}, snpNameMap, refFreq, metaFreq, snpFlag, 1, 0.5,
            outfile.string());
    },
                                  "", "freq-diff empty output " + precision);
    ok = check(!std::filesystem::exists(badSnpFile),
               "freq-diff empty output wrote a file " + precision) &&
         ok;
    return ok;
}

template <typename Scalar>
bool testFreqDiffOrderLog(const std::string& precision) {
    const FreqOrderFixture<Scalar> fixture;
    const std::filesystem::path outfile = casePath("freq-order-log");
    const std::string badSnpFile = outfile.string() + ".freq.badsnps";
    const std::string expected =
        "2 SNP(s) have large difference of allele frequency between the GWAS "
        "summary data and the reference sample. These SNPs have been saved in [" +
        badSnpFile + "].\n";

    bool ok = expectSuccessOutput([&] {
        fixture.run(outfile.string());
    },
                                  expected, "freq-diff order log " + precision);
    ok = check(readFileBytes(badSnpFile) == "rs21\nrs13\n",
               "freq-diff order log file " + precision) &&
         ok;
    std::filesystem::remove(badSnpFile);
    return ok;
}

template <typename Scalar>
bool testFatalFreqDiffTooMany(const std::string& precision) {
    const std::filesystem::path outfile = casePath("freq-too-many");
    const std::string badSnpFile = outfile.string() + ".freq.badsnps";
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> metaFreq(2, 2);
    metaFreq(0, 0) = static_cast<Scalar>(0.1);
    metaFreq(0, 1) = static_cast<Scalar>(0.9);
    metaFreq(1, 0) = static_cast<Scalar>(0.1);
    metaFreq(1, 1) = static_cast<Scalar>(0.9);
    const std::map<std::string, int> emptyMap;
    const std::vector<double> emptyRef;
    const std::vector<std::vector<bool>> snpFlag = {{true, true}, {true, true}};
    const std::string expected =
        "2 SNP(s) have large difference of allele frequency between the GWAS "
        "summary data and the reference sample. These SNPs have been saved in [" +
        badSnpFile + "].\n"
                     "Error: there are too many SNPs that have large difference in allele "
                     "frequency. Please check the GWAS summary data.\n"
                     "An error occurs, please check the options or data\n";

    bool ok = expectFatal([&] {
        SummaryFile::removeFreqDiffSnps<Scalar>(
            {"rsFatalB", "rsFatalA"}, {0, 1}, emptyMap, emptyRef, metaFreq,
            snpFlag, 2, 0.05, outfile.string());
    },
                          expected, "freq-diff too many " + precision);
    ok = check(readFileBytes(badSnpFile) == "rsFatalB\nrsFatalA\n",
               "freq-diff too many file " + precision) &&
         ok;
    std::filesystem::remove(badSnpFile);
    return ok;
}

template <typename Scalar>
bool testFatalFreqDiffUnwritable(const std::string& precision) {
    const std::filesystem::path outfile =
        casePath("freq-unwritable") / "missing" / "nested" / "result";
    const std::string badSnpFile = outfile.string() + ".freq.badsnps";
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> metaFreq(1, 2);
    metaFreq(0, 0) = static_cast<Scalar>(0.1);
    metaFreq(0, 1) = static_cast<Scalar>(0.9);
    const std::map<std::string, int> emptyMap;
    const std::vector<double> emptyRef;
    const std::vector<std::vector<bool>> snpFlag = {{true}, {true}};
    const std::string expected =
        "Error: cannot open file [" + badSnpFile + "] to write bad SNPs.\n"
                                                   "An error occurs, please check the options or data\n";

    return expectFatal([&] {
        SummaryFile::removeFreqDiffSnps<Scalar>(
            {"rsUnwritable"}, {0}, emptyMap, emptyRef, metaFreq, snpFlag, 2,
            0.05, outfile.string());
    },
                       expected, "freq-diff unwritable " + precision);
}

template <typename Scalar>
bool testBadSnpDiscoveryOrder(const std::string& precision) {
    const std::string label = "bad-snp discovery order " + precision;
    const Scalar nanValue = std::numeric_limits<Scalar>::quiet_NaN();
    BadSnpFixture<Scalar> fixture({"rsZeta", "rsAlpha"}, 1);
    fixture.set(0, 0, "A", "G", 0.25, nanValue, 0.125, 0.01, 1000);
    fixture.set(1, 0, "A", "G", 0.25, 0.5, nanValue, 0.01, 1000);
    const std::filesystem::path outfile = casePath("bad-snp-order");
    const std::string badSnpFile = outfile.string() + ".badsnps";
    const std::string expected =
        "2 SNPs have missing value or mismatched alleles. These SNPs have been "
        "saved in [" +
        badSnpFile + "].\n";

    bool ok = expectSuccessOutput([&] {
        fixture.run(1, 0, outfile.string());
    },
                                  expected, "bad-snp order log " + precision);
    ok = check(readFileBytes(badSnpFile) == "rsZeta\nrsAlpha\n",
               label + " file bytes") &&
         ok;
    std::filesystem::remove(badSnpFile);

    const auto result = fixture.run(1, 0, outfile.string());
    ok = checkStrings(result, {"rsAlpha", "rsZeta"}, label + " result") && ok;
    std::filesystem::remove(badSnpFile);
    return ok;
}

template <typename Scalar>
bool testBadSnpQuiet(const std::string& precision) {
    const std::string label = "bad-snp empty output " + precision;
    BadSnpFixture<Scalar> fixture({"rsQuiet"}, 1);
    fixture.set(0, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    const std::filesystem::path outfile = casePath("bad-snp-quiet");

    bool ok = expectSuccessOutput([&] {
        fixture.run(1, 0, outfile.string());
    },
                                  "", label);
    ok = check(!std::filesystem::exists(outfile.string() + ".badsnps"),
               label + " wrote a file") &&
         ok;
    return ok;
}

template <typename Scalar>
bool testFatalBadSnpUnwritable(const std::string& precision) {
    const std::filesystem::path outfile =
        casePath("bad-snp-unwritable") / "missing" / "nested" / "result";
    const std::string badSnpFile = outfile.string() + ".badsnps";
    const Scalar nanValue = std::numeric_limits<Scalar>::quiet_NaN();
    BadSnpFixture<Scalar> fixture({"rsUnwritable"}, 1);
    fixture.set(0, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.snpB(0, 0) = nanValue;
    const std::string expected =
        "Error: cannot open file [" + badSnpFile + "] to write bad SNPs.\n"
                                                   "An error occurs, please check the options or data\n";

    return expectFatal([&] {
        fixture.run(1, 0, outfile.string());
    },
                       expected, "bad-snp unwritable " + precision);
}
#endif

} // namespace

int main() {
    bool ok = true;
    ok = testInitMetaSnpMapOrder() && ok;
    ok = testInitMetaSnpMapEmpty() && ok;
    ok = testUpdateMetaSnpReorder() && ok;
    ok = testUpdateMetaSnpEmpty() && ok;
    ok = testUpdateMtcojoSnpRmStable() && ok;
    ok = testUpdateMtcojoSnpRmEmpty() && ok;
    ok = testTxtRows() && ok;
    ok = testTxtMissingValues() && ok;
    ok = testTxtHeaderOnly() && ok;
    ok = testGzRows() && ok;
    ok = testGzSkipsUnterminatedFinalRow() && ok;
    ok = testGzOverlongRowStopsSilently() && ok;
    ok = testGzHeaderOnly() && ok;
    ok = testSingleTraitReaders<double>("double") && ok;
    ok = testSingleTraitReaders<float>("float") && ok;
    ok = testFreqDiffExclusions<double>("double") && ok;
    ok = testFreqDiffExclusions<float>("float") && ok;
    ok = testFreqDiffThresholdOrder<double>("double") && ok;
    ok = testFreqDiffThresholdOrder<float>("float") && ok;
    ok = testBadSnpReferenceAlignment<double>("double") && ok;
    ok = testBadSnpReferenceAlignment<float>("float") && ok;
    ok = testBadSnpReferenceIndexZero<double>("double") && ok;
    ok = testBadSnpReferenceIndexZero<float>("float") && ok;
    ok = testBadSnpMissingAndMultiallelic<double>("double") && ok;
    ok = testBadSnpMissingAndMultiallelic<float>("float") && ok;
    ok = testBadSnpFirstTraitRestoration<double>("double") && ok;
    ok = testBadSnpFirstTraitRestoration<float>("float") && ok;
#ifndef _WIN32
    ok = testFatalDuplicateMetaSnp() && ok;
    ok = testFatalTxtRows() && ok;
    ok = testFatalGzRows() && ok;
    ok = testFatalSingleTraitTxt<double>("double") && ok;
    ok = testFatalSingleTraitTxt<float>("float") && ok;
    ok = testFatalSingleTraitGz<double>("double") && ok;
    ok = testFatalSingleTraitGz<float>("float") && ok;
    ok = testFreqDiffQuiet<double>("double") && ok;
    ok = testFreqDiffQuiet<float>("float") && ok;
    ok = testFreqDiffOrderLog<double>("double") && ok;
    ok = testFreqDiffOrderLog<float>("float") && ok;
    ok = testFatalFreqDiffTooMany<double>("double") && ok;
    ok = testFatalFreqDiffTooMany<float>("float") && ok;
    ok = testFatalFreqDiffUnwritable<double>("double") && ok;
    ok = testFatalFreqDiffUnwritable<float>("float") && ok;
    ok = testBadSnpDiscoveryOrder<double>("double") && ok;
    ok = testBadSnpDiscoveryOrder<float>("float") && ok;
    ok = testBadSnpQuiet<double>("double") && ok;
    ok = testBadSnpQuiet<float>("float") && ok;
    ok = testFatalBadSnpUnwritable<double>("double") && ok;
    ok = testFatalBadSnpUnwritable<float>("float") && ok;
#endif
    return ok ? 0 : 1;
}
