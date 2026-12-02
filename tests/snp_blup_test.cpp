#include "analysis/reml/REMLSampleLayout.h"
#include "analysis/reml/SNPBLUP.h"

#include <Eigen/Dense>

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Scalar>
bool checkEffects(const SNPBLUP::Matrix<Scalar>& actual, const double expected[2][2],
                  double tolerance, const char* label) {
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            if (std::abs(actual(i, j) - expected[i][j]) >= tolerance) {
                std::cerr << label << " differs at " << i << "," << j << ": "
                          << actual(i, j) << " != " << expected[i][j] << std::endl;
                return false;
            }
        }
    }
    return true;
}

bool checkOutput(const std::string& prefix, const double expected[2][2], double tolerance) {
    std::ifstream stream(prefix + ".snp.blp");
    std::ostringstream contents;
    contents << stream.rdbuf();
    stream.close();
    std::istringstream lines(contents.str());
    std::string line;
    int row = 0;
    while (std::getline(lines, line)) {
        if (!check(!line.empty() && line.back() == '\t', "BLUP output lost its trailing tab") ||
            !check(row < 2, "BLUP output has too many rows")) return false;
        std::istringstream fields(line);
        std::string snp;
        std::string allele;
        double first = 0.0;
        double second = 0.0;
        if (!check(static_cast<bool>(fields >> snp >> allele >> first >> second),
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

bool writeFile(const std::filesystem::path& path, const std::string& contents) {
    std::ofstream output(path, std::ios::binary);
    output << contents;
    output.close();
    return check(static_cast<bool>(output), "could not write " + path.string());
}

bool testReadGeneticValues(const std::filesystem::path& directory) {
    const auto path = directory / "individual.blup";
    // The only-ID row is skipped, the first record has fields beyond the final
    // width, the last record has no trailing newline, and its six fields are
    // the final split count even though the first record has eight.
    const std::string contents =
        "F2 B 10.5x 20.5y 30.5z 40.5w 50.5extra 60.5 70.5 80.5\n"
        "F3 C\n"
        "GHOST Z 1 2 3 4 5 6\n"
        "F1 A 1.25 2.25 3.25 4.25 5.25 6.25 7.25\n"
        "F2 B 11 21 31 41 51 61\n"
        "F1 A 7 8 9 10 11 12";
    if (!writeFile(path, contents)) return false;
    std::ifstream input(path);
    if (!check(static_cast<bool>(input), "could not open " + path.string())) return false;
    const SNPBLUP::GeneticValues values = SNPBLUP::readGeneticValues(input);
    input.close();

    const std::vector<std::string> expectedIds{
        "F2:B", "GHOST:Z", "F1:A", "F2:B", "F1:A"};
    const std::vector<std::vector<std::string>> expectedRows{
        {"10.5x", "20.5y", "30.5z", "40.5w", "50.5extra", "60.5", "70.5", "80.5"},
        {"1", "2", "3", "4", "5", "6"},
        {"1.25", "2.25", "3.25", "4.25", "5.25", "6.25", "7.25"},
        {"11", "21", "31", "41", "51", "61"},
        {"7", "8", "9", "10", "11", "12"},
    };
    bool ok = check(values.ids == expectedIds, "genetic-value IDs differ");
    ok = check(values.rows == expectedRows, "genetic-value rows differ") && ok;
    ok = check(values.columnCount == 6,
               "genetic-value column count does not follow the final split") &&
         ok;

    // A skipped row still leaves its split count as the final column count.
    const auto skippedPath = directory / "skipped.blup";
    if (!writeFile(skippedPath, "F1 A 1 2 3 4\nF2 B\n")) return false;
    std::ifstream skippedInput(skippedPath);
    if (!check(static_cast<bool>(skippedInput),
               "could not open " + skippedPath.string())) return false;
    const SNPBLUP::GeneticValues skipped =
        SNPBLUP::readGeneticValues(skippedInput);
    skippedInput.close();
    ok = check(skipped.ids == std::vector<std::string>{"F1:A"},
               "skipped row was appended") &&
         ok;
    ok = check(skipped.rows == std::vector<std::vector<std::string>>{
                                   {"1", "2", "3", "4"}},
               "skipped row changed the kept rows") &&
         ok;
    ok = check(skipped.columnCount == 0,
               "skipped row did not update the final column count") &&
         ok;
    return ok;
}

template <typename Scalar>
bool testAlignGeneticValues(const std::string& name) {
    const std::string label = "align genetic values<" + name + ">";
    // Keep rows are F2:B, F1:C, F1:A, F1:A. F1:A maps to its first keep row 2,
    // so the repeated keep row 3 stays untouched. File order is shuffled,
    // GHOST:Z and F3:D are unknown, and the later F1:A record wins. The
    // column count keeps two pairs from rows that carry an odd trailing field.
    const std::vector<std::string> ids = {
        "F1:A", "GHOST:Z", "F2:B", "F1:A", "F3:D"};
    const std::vector<std::vector<std::string>> rows = {
        {"1.5junk", "-2.5tail", "3.5abc", "4.5extra", "5.5ignored"},
        {"100", "200", "300", "400", "500"},
        {"4.25junk", "-2.5odd", "junk", "4.5odd", "5.5ignored"},
        {"7.75x", "8.75y", "9.75z", "10.75w", "11.75ignored"},
        {"11", "12", "13", "14", "15"},
    };
    const std::vector<std::string> familyIds{"F2", "F1", "F1"};
    const std::vector<std::string> individualIds{"B", "C", "A"};
    const std::vector<int> keep{0, 1, 2, 2};
    const REMLSampleLayout::SampleMap sampleMap =
        REMLSampleLayout::makeSampleMap(familyIds, individualIds, keep);
    const auto sentinel = static_cast<Scalar>(-9876.5);
    SNPBLUP::Matrix<Scalar> destination(4, 3);
    destination.setConstant(sentinel);
    Scalar* const data = destination.data();

    SNPBLUP::alignGeneticValues(destination, ids, rows, sampleMap.idRows, 4);

    bool ok = check(destination.rows() == 4 && destination.cols() == 3,
                    label + " resized the destination");
    ok = check(destination.data() == data,
               label + " reallocated the destination") &&
         ok;
    const Scalar expected[4][3] = {
        {static_cast<Scalar>(4.25), static_cast<Scalar>(0.0), sentinel},
        {sentinel, sentinel, sentinel},
        {static_cast<Scalar>(7.75), static_cast<Scalar>(9.75), sentinel},
        {sentinel, sentinel, sentinel},
    };
    for (int row = 0; row < 4; row++) {
        for (int column = 0; column < 3; column++) {
            if (destination(row, column) == expected[row][column]) continue;
            ok = check(false, label + " differs at " + std::to_string(row) + "," + std::to_string(column));
        }
    }

    // Fields beyond columnCount are ignored even when they form another pair.
    const std::vector<std::string> extraIds{"F1:A"};
    const std::vector<std::vector<std::string>> extraRows{
        {"1.5", "2.5", "3.5", "4.5", "5.5", "6.5", "7.5", "8.5"}};
    const std::map<std::string, int> extraSampleRows{{"F1:A", 0}};
    SNPBLUP::Matrix<Scalar> extra(1, 4);
    extra.setConstant(sentinel);
    Scalar* const extraData = extra.data();
    SNPBLUP::alignGeneticValues(extra, extraIds, extraRows, extraSampleRows, 6);
    ok = check(extra.rows() == 1 && extra.cols() == 4,
               label + " resized the extra destination") &&
         ok;
    ok = check(extra.data() == extraData,
               label + " reallocated the extra destination") &&
         ok;
    const Scalar extraExpected[3] = {
        static_cast<Scalar>(1.5), static_cast<Scalar>(3.5),
        static_cast<Scalar>(5.5)};
    for (int column = 0; column < 3; column++) {
        ok = check(extra(0, column) == extraExpected[column],
                   label + " extra pair differs at column " + std::to_string(column)) &&
             ok;
    }
    ok = check(extra(0, 3) == sentinel,
               label + " wrote a pair beyond columnCount") &&
         ok;
    return ok;
}

template <typename Scalar>
bool testPrecision(const std::filesystem::path& directory, const std::string& name,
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
    if (!checkEffects(hard, hardExpected, tolerance, "hard-call BLUP")) return false;

    std::vector<std::vector<float>> genoDose{{0.0f, 1.0f}, {1.0f, 1.0f}, {2.0f, 1.0f}, {1.0f, 1.0f}};
    const std::vector<double> dosageMu{1.0, 1.0};
    const SNPBLUP::Input dosageInput{include, keep, dosageMu};
    const SNPBLUP::Matrix<Scalar> dosage = SNPBLUP::dosage(dosageInput, genoDose, genetic);
    const double dosageExpected[2][2] = {{1.5, -2.25}, {0.0, 0.0}};
    if (!checkEffects(dosage, dosageExpected, tolerance, "dosage BLUP")) return false;
    const double centeredExpected[4] = {-1.0, 0.0, 1.0, 0.0};
    for (int i = 0; i < 4; i++) {
        if (!check(genoDose[i][0] == centeredExpected[i] && genoDose[i][1] == 0.0f,
                   "dosage was not centered in place")) return false;
    }

    SNPBLUP::write(hard, include, {"rs0", "rs1"}, {"A", "G"}, (directory / (name + "_hard")).string());
    if (!checkOutput((directory / (name + "_hard")).string(), hardExpected, 2e-5)) return false;
    SNPBLUP::write(dosage, include, {"rs0", "rs1"}, {"A", "G"}, (directory / (name + "_dosage")).string());
    return checkOutput((directory / (name + "_dosage")).string(), dosageExpected, 2e-5);
}

} // namespace

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_snp_blup_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = testReadGeneticValues(directory) &&
                        testAlignGeneticValues<float>("float") &&
                        testAlignGeneticValues<double>("double") &&
                        testPrecision<float>(directory, "float", 2e-5) &&
                        testPrecision<double>(directory, "double", 1e-10);
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
