#include "individual/formats/DosageMap.h"

#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
#include <sched.h>
#include <sstream>
#include <cstdlib>
#include <string>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

const char* const kHeaderError =
    "Error: Reading dosage data failed. Please check the format of the map file.\n"
    "An error occurs, please check the options or data\n";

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

bool checkDoubles(const std::vector<double>& actual,
                  const std::vector<double>& expected,
                  const std::string& label) {
    return check(actual == expected, label + " differ");
}

bool checkInts(const std::vector<int>& actual,
               const std::vector<int>& expected,
               const std::string& label) {
    return check(actual == expected, label + " differ");
}

bool checkMap(const std::map<std::string, int>& actual,
              const std::map<std::string, int>& expected,
              const std::string& label) {
    return check(actual == expected, label + " differ");
}

DosageMap::Mach readPlain(const std::string& contents, const std::string& filename = "plain.info") {
    std::istringstream input(contents);
    return DosageMap::readMach(input, filename);
}

DosageMap::Mach readGz(const std::string& contents, const std::string& filename = "plain.info.gz") {
    std::istringstream input(contents);
    return DosageMap::readMachGz(input, filename);
}

DosageMap::Beagle readBeagleMap(const std::string& contents,
                                const std::string& filename = "beagle.info") {
    std::istringstream input(contents);
    return DosageMap::readBeagle(input, filename);
}

DosageMap::RsqUpdate readRsqUpdate(const std::string& contents,
                                   const std::map<std::string, int>& snpNameMap,
                                   int snpCount) {
    std::istringstream input(contents);
    return DosageMap::readRsq(input, snpNameMap, snpCount);
}

const std::map<std::string, int> kRsqMap = {{"rs1", 2}, {"rs2", 0}, {"rs3", 1}};

std::filesystem::path writeTempIds(const std::string& contents) {
    static int caseIndex = 0;
    const auto path = std::filesystem::temp_directory_path() /
                      ("gcta_dosage_ids_" + std::to_string(getpid()) + "_" +
                       std::to_string(caseIndex++) + ".txt");
    std::ofstream output(path);
    output << contents;
    output.close();
    return path;
}

DosageMap::MachIndividuals readIndividuals(const std::string& contents,
                                           const DosageMap::MachFilter& filter = {}) {
    std::istringstream input(contents);
    return DosageMap::readMachIndividuals(input, filter);
}

bool testMachFilterReadsIdLists() {
    const auto keep = writeTempIds("F1 I1\nF2 I2\n");
    const auto remove = writeTempIds("F3 I3\n");
    const DosageMap::MachFilter filter =
        DosageMap::readMachFilter(keep.string(), remove.string(), "");
    std::filesystem::remove(keep);
    std::filesystem::remove(remove);
    return check(filter.keepEnabled && filter.removeEnabled && !filter.blupEnabled,
                 "filter enable flags differ") &&
           checkMap(filter.keep, {{"F1:I1", 0}, {"F2:I2", 1}}, "keep IDs") &&
           checkMap(filter.remove, {{"F3:I3", 0}}, "remove IDs") &&
           check(filter.blup.empty(), "blup map is not empty");
}

bool testMachFilterKeepsFirstDuplicateIndex() {
    const auto keep = writeTempIds("F1 I1\nF1 I1\n");
    const DosageMap::MachFilter filter = DosageMap::readMachFilter(keep.string(), "", "");
    std::filesystem::remove(keep);
    return checkMap(filter.keep, {{"F1:I1", 0}}, "duplicate keep IDs");
}

bool testMachIndividualsIds() {
    const DosageMap::MachIndividuals individuals =
        readIndividuals("F1:I0 DOSE 0 1 2\nF1:I1 DOSE 3 4 5\nF2>I2 DOSE 6 7 8\n");
    return checkStrings(individuals.familyIds, {"F1:I0", "F1:I1", "F"}, "family IDs") &&
           checkStrings(individuals.individualIds, {"F1:I0", "F1:I1", "I2"}, "individual IDs") &&
           checkStrings(individuals.ids, {"F1:I0:F1:I0", "F1:I1:F1:I1", "F:I2"}, "joined IDs") &&
           checkInts(individuals.selected, {1, 1, 1}, "selection flags");
}

bool testMachIndividualsFiltering() {
    DosageMap::MachFilter filter;
    filter.keepEnabled = true;
    filter.keep = {{"F1:I1:F1:I1", 0}};
    DosageMap::MachIndividuals individuals =
        readIndividuals("F1:I0 DOSE\nF1:I1 DOSE\nF1:I2 DOSE\n", filter);
    bool ok = checkStrings(individuals.ids, {"F1:I1:F1:I1"}, "keep-filtered IDs") &&
              checkInts(individuals.selected, {0, 1, 0}, "keep-filtered selection");

    filter = {};
    filter.removeEnabled = true;
    filter.remove = {{"F1:I1:F1:I1", 0}};
    individuals = readIndividuals("F1:I0 DOSE\nF1:I1 DOSE\nF1:I2 DOSE\n", filter);
    ok = checkStrings(individuals.ids, {"F1:I0:F1:I0", "F1:I2:F1:I2"}, "remove-filtered IDs") &&
         checkInts(individuals.selected, {1, 0, 1}, "remove-filtered selection") && ok;

    filter = {};
    filter.blupEnabled = true;
    filter.blup = {{"F1:I2:F1:I2", 0}};
    individuals = readIndividuals("F1:I0 DOSE\nF1:I1 DOSE\nF1:I2 DOSE\n", filter);
    return checkStrings(individuals.ids, {"F1:I2:F1:I2"}, "blup-filtered IDs") &&
           checkInts(individuals.selected, {0, 0, 1}, "blup-filtered selection") && ok;
}

bool testMachIndividualsStopsAtBlankLine() {
    const DosageMap::MachIndividuals individuals =
        readIndividuals("F1:I0 DOSE\n\nF1:I1 DOSE\n");
    return checkStrings(individuals.ids, {"F1:I0:F1:I0"}, "blank-line termination") &&
           checkInts(individuals.selected, {1}, "blank-line selection");
}

bool testMachIndividualsEmptyAndUnterminated() {
    const DosageMap::MachIndividuals empty = readIndividuals("");
    const DosageMap::MachIndividuals unterminated = readIndividuals("F1:I0 DOSE 0");
    return check(empty.selected.empty(), "empty input was not empty") &&
           checkStrings(unterminated.ids, {"F1:I0:F1:I0"}, "unterminated row") &&
           checkInts(unterminated.selected, {1}, "unterminated selection");
}

DosageMap::MachDosage readDosage(const std::string& contents, int snpCount,
                                 const std::vector<int>& mask, int retained,
                                 const std::vector<int>& selected) {
    std::istringstream input(contents);
    return DosageMap::readMachDosage(input, snpCount, mask, retained, selected);
}

bool checkMatrix(const std::vector<std::vector<float>>& actual,
                 const std::vector<std::vector<float>>& expected,
                 const std::string& label) {
    return check(actual == expected, label + " differ");
}

bool testMachDosageValues() {
    const DosageMap::MachDosage dosage = readDosage(
        "F1:I0 DOSE 0 1 2\nF1:I1 DOSE 3 4 5\nF1:I2 DOSE 6 7 8\n",
        3, {1, 1, 1}, 3, {1, 0, 1});
    return checkMatrix(dosage.values, {{0, 1, 2}, {6, 7, 8}}, "dosage values") &&
           check(!dosage.missing, "no missing values expected");
}

bool testMachDosageMask() {
    const DosageMap::MachDosage dosage = readDosage(
        "F1:I0 DOSE 0 1 2\nF1:I1 DOSE 3 4 5\nF1:I2 DOSE 6 7 8\n",
        3, {1, 0, 1}, 2, {1, 0, 1});
    return checkMatrix(dosage.values, {{0, 2}, {6, 8}}, "masked dosage values");
}

bool testMachDosageMissingSentinels() {
    const DosageMap::MachDosage dosage = readDosage(
        "F1:I0 DOSE 0 X 2\nF1:I1 DOSE 3 4 NA\n", 3, {1, 1, 1}, 3, {1, 1});
    return checkMatrix(dosage.values, {{0, 1e6, 2}, {3, 4, 1e6}}, "missing sentinels") &&
           check(dosage.missing, "missing flag was not set");
}

bool testMachDosageShortRowReusesToken() {
    const DosageMap::MachDosage dosage = readDosage(
        "F1:I0 DOSE 0 1\n", 3, {1, 1, 1}, 3, {1});
    return checkMatrix(dosage.values, {{0, 1, 1}}, "short row token reuse");
}

bool testMachDosageStopsAtMalformedRow() {
    const DosageMap::MachDosage dosage = readDosage(
        "F1:I0 DOSE 0 1 2\nF1:I1\nF1:I2 DOSE 6 7 8\n", 3, {1, 1, 1}, 3, {1, 1, 1});
    return checkMatrix(dosage.values, {{0, 1, 2}, {0, 0, 0}, {0, 0, 0}},
                       "malformed row termination");
}

bool testMachDosageEmptySelection() {
    const DosageMap::MachDosage dosage = readDosage("", 3, {1, 1, 1}, 3, {});
    return check(dosage.values.empty(), "empty selection produced rows");
}

bool testBeagleSamples() {
    std::istringstream input("0 0 0 I0 I1 I2\nrs0 A G 0 1 2\n");
    return checkStrings(DosageMap::readBeagleSamples(input), {"I0", "I1", "I2"},
                        "BEAGLE sample IDs");
}

bool testBeagleSamplesShortHeader() {
    std::istringstream input("0 0\n");
    return check(DosageMap::readBeagleSamples(input).empty(), "short header produced IDs");
}

std::vector<std::vector<float>> readBeagleValues(const std::string& contents,
                                                 const std::vector<std::string>& names,
                                                 const std::vector<int>& snpMask,
                                                 const std::vector<int>& individualMask,
                                                 int retainedSnp, int retainedIndividual) {
    std::istringstream input(contents);
    return DosageMap::readBeagleDosage(input, names, snpMask, individualMask,
                                       retainedSnp, retainedIndividual);
}

bool testBeagleDosageValues() {
    const auto values = readBeagleValues("rs0 A G 0 1 2\nrs1 A G 3 4 5\n",
                                         {"rs0", "rs1"}, {1, 1}, {1, 1, 1}, 2, 3);
    return checkMatrix(values, {{0, 3}, {1, 4}, {2, 5}}, "BEAGLE dosage values");
}

bool testBeagleDosageMasks() {
    const auto snpMasked = readBeagleValues("rs0 A G 0 1 2\nrs1 A G 3 4 5\n",
                                            {"rs0", "rs1"}, {1, 0}, {1, 1, 1}, 1, 3);
    const auto individualMasked = readBeagleValues("rs0 A G 0 1 2\nrs1 A G 3 4 5\n",
                                                   {"rs0", "rs1"}, {1, 1}, {1, 0, 1}, 2, 2);
    return checkMatrix(snpMasked, {{0}, {1}, {2}}, "BEAGLE SNP mask") &&
           checkMatrix(individualMasked, {{0, 3}, {2, 5}}, "BEAGLE individual mask");
}

bool testBeagleDosageDropsUnterminatedRow() {
    const auto values = readBeagleValues("rs0 A G 0 1 2", {"rs0"}, {1}, {1, 1, 1}, 1, 3);
    return checkMatrix(values, {{0}, {0}, {0}}, "unterminated BEAGLE row");
}

bool testBeagleDosageShortRowReusesValue() {
    const auto values = readBeagleValues("rs0 A G 0 1\n", {"rs0"}, {1}, {1, 1, 1}, 1, 3);
    return checkMatrix(values, {{0}, {1}, {1}}, "short BEAGLE row");
}

bool testPlainValid() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.125 0.25 0.375 0.123456789\n"
        "rsB C T 0.5 0.625 0.75 0.987654321 0.875 extra\n"
        "rsC G A 0.0001 0.0002 0.0003 1e-9\n";
    const DosageMap::Mach map = readPlain(contents);

    return checkStrings(map.snpNames, {"rsA", "rsB", "rsC"}, "SNP names") &&
           checkStrings(map.firstAlleles, {"A", "C", "G"}, "first alleles") &&
           checkStrings(map.secondAlleles, {"G", "T", "A"}, "second alleles") &&
           checkDoubles(map.rsq, {0.123456789, 0.987654321, 1e-9}, "Rsq values");
}

bool testPlainRsqHat() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq_hat\n"
        "rsD T C 0.2 0.3 0.4 0.8125\n";
    const DosageMap::Mach map = readPlain(contents);

    return checkStrings(map.snpNames, {"rsD"}, "Rsq_hat SNP names") &&
           checkStrings(map.firstAlleles, {"T"}, "Rsq_hat first alleles") &&
           checkStrings(map.secondAlleles, {"C"}, "Rsq_hat second alleles") &&
           checkDoubles(map.rsq, {0.8125}, "Rsq_hat values");
}

bool testPlainFinalRowWithoutNewline() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "rsB C T 0.5 0.6 0.7 0.8";
    const DosageMap::Mach map = readPlain(contents);

    return checkStrings(map.snpNames, {"rsA", "rsB"}, "unterminated final SNP names") &&
           checkDoubles(map.rsq, {0.4, 0.8}, "unterminated final Rsq values");
}

bool testPlainBlankLineTerminates() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "\n"
        "rsB C T 0.5 0.6 0.7 0.8\n";
    const DosageMap::Mach map = readPlain(contents);

    return checkStrings(map.snpNames, {"rsA"}, "blank-line SNP names") &&
           checkStrings(map.firstAlleles, {"A"}, "blank-line first alleles") &&
           checkStrings(map.secondAlleles, {"G"}, "blank-line second alleles") &&
           checkDoubles(map.rsq, {0.4}, "blank-line Rsq values");
}

bool testGzModeTerminatedText() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "rsB C T 0.5 0.6 0.7 0.8\n";
    const DosageMap::Mach map = readGz(contents);

    return checkStrings(map.snpNames, {"rsA", "rsB"}, "gz-mode SNP names") &&
           checkStrings(map.firstAlleles, {"A", "C"}, "gz-mode first alleles") &&
           checkStrings(map.secondAlleles, {"G", "T"}, "gz-mode second alleles") &&
           checkDoubles(map.rsq, {0.4, 0.8}, "gz-mode Rsq values");
}

bool testGzModeSkipsUnterminatedFinalRow() {
    const std::string contents =
        "SNP AL1 AL2 Freq1 MAF Quality Rsq\n"
        "rsA A G 0.1 0.2 0.3 0.4\n"
        "rsB C T 0.5 0.6 0.7 0.8";
    const DosageMap::Mach map = readGz(contents);

    return checkStrings(map.snpNames, {"rsA"}, "gz-mode unterminated final SNP names") &&
           checkStrings(map.firstAlleles, {"A"}, "gz-mode unterminated final first alleles") &&
           checkStrings(map.secondAlleles, {"G"}, "gz-mode unterminated final second alleles") &&
           checkDoubles(map.rsq, {0.4}, "gz-mode unterminated final Rsq values");
}

bool testBeagleValid() {
    const std::string contents =
        "#CHROM SNP BP A1 A2 X X X 0 0 0 0 0\n"
        "1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5\n"
        "2 rs1 2000 C T y y y 0.5 0.6 0.7 0.8 0.9\n";
    const DosageMap::Beagle map = readBeagleMap(contents);

    return checkInts(map.chromosomes, {1, 2}, "BEAGLE chromosomes") &&
           checkStrings(map.snpNames, {"rs0", "rs1"}, "BEAGLE SNP names") &&
           checkInts(map.positions, {1000, 2000}, "BEAGLE positions") &&
           checkStrings(map.firstAlleles, {"A", "C"}, "BEAGLE first alleles") &&
           checkStrings(map.secondAlleles, {"G", "T"}, "BEAGLE second alleles") &&
           checkDoubles(map.rsq, {0.3, 0.7}, "BEAGLE Rsq values");
}

bool testBeagleFinalRowWithoutNewline() {
    const std::string skipped =
        "#CHROM SNP BP A1 A2 X X X 0 0 0 0 0\n"
        "1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5\n"
        "2 rs1 2000 C T y y y 0.5 0.6 0.7 0.8 0.9";
    const DosageMap::Beagle skippedMap = readBeagleMap(skipped);
    const std::string terminated = skipped + "\n";
    const DosageMap::Beagle terminatedMap = readBeagleMap(terminated);

    return checkInts(skippedMap.chromosomes, {1}, "BEAGLE unterminated final chromosomes") &&
           checkStrings(skippedMap.snpNames, {"rs0"}, "BEAGLE unterminated final SNP names") &&
           checkDoubles(skippedMap.rsq, {0.3}, "BEAGLE unterminated final Rsq values") &&
           checkInts(terminatedMap.chromosomes, {1, 2}, "BEAGLE terminated chromosomes") &&
           checkStrings(terminatedMap.snpNames, {"rs0", "rs1"}, "BEAGLE terminated SNP names") &&
           checkDoubles(terminatedMap.rsq, {0.3, 0.7}, "BEAGLE terminated Rsq values");
}

bool testBeagleHeaderOnly() {
    const DosageMap::Beagle map =
        readBeagleMap("#CHROM SNP BP A1 A2 X X X 0 0 0 0 0\n");

    return checkInts(map.chromosomes, {}, "BEAGLE header-only chromosomes") &&
           checkStrings(map.snpNames, {}, "BEAGLE header-only SNP names") &&
           checkInts(map.positions, {}, "BEAGLE header-only positions") &&
           checkStrings(map.firstAlleles, {}, "BEAGLE header-only first alleles") &&
           checkStrings(map.secondAlleles, {}, "BEAGLE header-only second alleles") &&
           checkDoubles(map.rsq, {}, "BEAGLE header-only Rsq values");
}

bool testBeagleOverlongRowStopsSilently() {
    const std::string contents =
        "#CHROM SNP BP A1 A2 X X X 0 0 0 0 0\n"
        "1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5\n"
        "2 " +
        std::string(1200, 'x') + "\n"
                                 "3 rs2 3000 A G x x x 0.1 0.2 0.3 0.4 0.5\n";
    const DosageMap::Beagle map = readBeagleMap(contents);

    return checkInts(map.chromosomes, {1}, "BEAGLE overlong row chromosomes") &&
           checkStrings(map.snpNames, {"rs0"}, "BEAGLE overlong row SNP names") &&
           checkDoubles(map.rsq, {0.3}, "BEAGLE overlong row Rsq values");
}

bool testReadRsqUpdatesKnownSnps() {
    const DosageMap::RsqUpdate update =
        readRsqUpdate("rs1 0.9\nrs9 3.0\nrs2 0.5\n", kRsqMap, 3);

    return checkDoubles(update.values, {0.5, 0.0, 0.9}, "Rsq values") &&
           check(update.updated == 2, "Rsq updated count differs");
}

bool testReadRsqDiscardsExtraTokens() {
    const DosageMap::RsqUpdate update =
        readRsqUpdate("rs1 0.9 ignored tokens\nrs2 0.5\n", kRsqMap, 3);

    return checkDoubles(update.values, {0.5, 0.0, 0.9}, "extra-token Rsq values") &&
           check(update.updated == 2, "extra-token Rsq updated count differs");
}

bool testReadRsqSkipsBareFinalName() {
    const DosageMap::RsqUpdate update = readRsqUpdate("rs1 0.9\nrs2", kRsqMap, 3);

    return checkDoubles(update.values, {0.0, 0.0, 0.9}, "bare final name Rsq values") &&
           check(update.updated == 1, "bare final name Rsq updated count differs");
}

bool testReadRsqFinalValueWithoutNewline() {
    const DosageMap::RsqUpdate update = readRsqUpdate("rs1 0.9\nrs2 0.5", kRsqMap, 3);

    return checkDoubles(update.values, {0.5, 0.0, 0.9}, "unterminated Rsq values") &&
           check(update.updated == 2, "unterminated Rsq updated count differs");
}

bool testReadRsqEmptyInput() {
    const DosageMap::RsqUpdate update = readRsqUpdate("", kRsqMap, 3);

    return checkDoubles(update.values, {0.0, 0.0, 0.0}, "empty Rsq values") &&
           check(update.updated == 0, "empty Rsq updated count differs");
}

bool testFilterRsq() {
    const std::map<std::string, int> snpNameMap = {{"rsA", 2}, {"rsB", 0}, {"rsC", 1}};
    const DosageMap::RsqFilter filter =
        DosageMap::filterRsq(snpNameMap, {0.7, 0.3, 0.9}, 0.5);

    return checkMap(filter.snpNameMap, {{"rsA", 2}, {"rsB", 0}}, "filtered SNP names") &&
           checkInts(filter.include, {0, 2}, "filtered include indices");
}

bool testFilterRsqKeepsCutoffValue() {
    const std::map<std::string, int> snpNameMap = {{"rsA", 2}, {"rsB", 0}, {"rsC", 1}};
    const DosageMap::RsqFilter filter =
        DosageMap::filterRsq(snpNameMap, {0.5, 0.499, 0.9}, 0.5);

    return checkMap(filter.snpNameMap, {{"rsA", 2}, {"rsB", 0}}, "cutoff SNP names") &&
           checkInts(filter.include, {0, 2}, "cutoff include indices");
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

std::string beagleFatal(const std::string& row) {
    return "Error: Reading SNP summary information filed? Please check the format of [beagle.info].\n"
           "Error line: " +
           row + "\n"
                 "An error occurs, please check the options or data\n";
}

std::string invalidRsqFatal(const std::string& name) {
    return "Error: invalid value of imputation Rsq for the SNP " + name + ".\n"
                                                                          "An error occurs, please check the options or data\n";
}

const char* const kNoRsqRetained =
    "Error: no SNP is retained for analysis.\n"
    "An error occurs, please check the options or data\n";

bool expectFatal(const std::function<void()>& action,
                 const std::string& expected,
                 const std::string& label) {
    static int caseIndex = 0;
    const auto path = std::filesystem::temp_directory_path() /
                      ("gcta_dosage_map_" + std::to_string(getpid()) + "_" +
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
    if (!check(WIFEXITED(status) && WEXITSTATUS(status) != 0, label + " was accepted")) return false;
    if (stripAnsi(contents) == expected) return true;
    std::cerr << label << " diagnostic differs\nexpected:\n[" << expected
              << "]\nactual:\n[" << stripAnsi(contents) << "]" << std::endl;
    return false;
}

bool testFatalHeaders() {
    bool ok = true;
    ok = expectFatal([] { readPlain("SNP AL1 AL2 Freq1 MAF Quality\n"); },
                     kHeaderError, "plain six-column header") &&
         ok;
    ok = expectFatal([] { readPlain("SNP AL1 AL2 Freq1 MAF Quality Bad\n"); },
                     kHeaderError, "plain invalid seventh label") &&
         ok;
    ok = expectFatal([] { readGz("SNP AL1 AL2 Freq1 MAF Quality Rsq_hat\n"); },
                     kHeaderError, "gz-mode Rsq_hat header") &&
         ok;
    ok = expectFatal([] { readPlain(""); }, kHeaderError, "empty input") && ok;
    return ok;
}

bool testFatalRows() {
    const std::string missingAllele =
        "Error: Reading dosage data failed. Please check the format of the map file.\n"
        "Error occurs in line: rsA A\n"
        "An error occurs, please check the options or data\n";
    const std::string missingQuality =
        "Error: Reading dosage data failed. Please check the format of the map file.\n"
        "Error occurs in line: rsA A G 0.1 0.2\n"
        "An error occurs, please check the options or data\n";

    bool ok = true;
    ok = expectFatal([] {
             readPlain("SNP AL1 AL2 Freq1 MAF Quality Rsq\nrsA A\n");
         },
                     missingAllele, "row missing an allele") &&
         ok;
    ok = expectFatal([] {
             readPlain("SNP AL1 AL2 Freq1 MAF Quality Rsq\nrsA A G 0.1 0.2\n");
         },
                     missingQuality, "row missing quality") &&
         ok;
    return ok;
}

bool testFatalBeagleRows() {
    const std::string header = "#CHROM SNP BP A1 A2 X X X 0 0 0 0 0\n";
    bool ok = true;
    ok = expectFatal([header] {
             readBeagleMap(header + "1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4\n");
         },
                     beagleFatal("1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4"), "BEAGLE 12-token row") &&
         ok;
    ok = expectFatal([header] {
             readBeagleMap(header + "1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5 0.6\n");
         },
                     beagleFatal("1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5 0.6"), "BEAGLE 14-token row") &&
         ok;
    ok = expectFatal([header] {
             readBeagleMap(header + "\n");
         },
                     beagleFatal(""), "BEAGLE blank row") &&
         ok;
    ok = expectFatal([header] {
             readBeagleMap(header + "1 rs0 1000 A\n");
         },
                     beagleFatal("1 rs0 1000 A"), "BEAGLE row missing an allele") &&
         ok;
    ok = expectFatal([header] {
             readBeagleMap(header + "chr1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5\n");
         },
                     beagleFatal("chr1 rs0 1000 A G x x x 0.1 0.2 0.3 0.4 0.5"), "BEAGLE non-integer chromosome") &&
         ok;
    ok = expectFatal([header] {
             readBeagleMap(header + "1 rs0 pos A G x x x 0.1 0.2 0.3 0.4 0.5\n");
         },
                     beagleFatal("1 rs0 pos A G x x x 0.1 0.2 0.3 0.4 0.5"), "BEAGLE non-integer position") &&
         ok;
    return ok;
}

bool testFatalRsq() {
    bool ok = true;
    ok = expectFatal([] {
             readRsqUpdate("rs1 2.1\n", kRsqMap, 3);
         },
                     invalidRsqFatal("rs1"), "Rsq above 2.0") &&
         ok;
    ok = expectFatal([] {
             readRsqUpdate("rs2 -0.1\n", kRsqMap, 3);
         },
                     invalidRsqFatal("rs2"), "negative Rsq") &&
         ok;
    ok = expectFatal([] {
             const std::map<std::string, int> snpNameMap = {{"rsA", 2}, {"rsB", 0}, {"rsC", 1}};
             DosageMap::filterRsq(snpNameMap, {0.7, 0.3, 0.9}, 1.0);
         },
                     kNoRsqRetained, "filter removes every SNP") &&
         ok;
    return ok;
}
#endif

} // namespace

int main() {
    bool ok = true;
    ok = testPlainValid() && ok;
    ok = testPlainRsqHat() && ok;
    ok = testPlainFinalRowWithoutNewline() && ok;
    ok = testPlainBlankLineTerminates() && ok;
    ok = testGzModeTerminatedText() && ok;
    ok = testGzModeSkipsUnterminatedFinalRow() && ok;
    ok = testBeagleValid() && ok;
    ok = testBeagleFinalRowWithoutNewline() && ok;
    ok = testBeagleHeaderOnly() && ok;
    ok = testBeagleOverlongRowStopsSilently() && ok;
    ok = testReadRsqUpdatesKnownSnps() && ok;
    ok = testReadRsqDiscardsExtraTokens() && ok;
    ok = testReadRsqSkipsBareFinalName() && ok;
    ok = testReadRsqFinalValueWithoutNewline() && ok;
    ok = testReadRsqEmptyInput() && ok;
    ok = testFilterRsq() && ok;
    ok = testFilterRsqKeepsCutoffValue() && ok;
    ok = testMachFilterReadsIdLists() && ok;
    ok = testMachFilterKeepsFirstDuplicateIndex() && ok;
    ok = testMachIndividualsIds() && ok;
    ok = testMachIndividualsFiltering() && ok;
    ok = testMachIndividualsStopsAtBlankLine() && ok;
    ok = testMachIndividualsEmptyAndUnterminated() && ok;
    ok = testMachDosageValues() && ok;
    ok = testMachDosageMask() && ok;
    ok = testMachDosageMissingSentinels() && ok;
    ok = testMachDosageShortRowReusesToken() && ok;
    ok = testMachDosageStopsAtMalformedRow() && ok;
    ok = testMachDosageEmptySelection() && ok;
    ok = testBeagleSamples() && ok;
    ok = testBeagleSamplesShortHeader() && ok;
    ok = testBeagleDosageValues() && ok;
    ok = testBeagleDosageMasks() && ok;
    ok = testBeagleDosageDropsUnterminatedRow() && ok;
    ok = testBeagleDosageShortRowReusesValue() && ok;
#ifndef _WIN32
    ok = testFatalHeaders() && ok;
    ok = testFatalRows() && ok;
    ok = testFatalBeagleRows() && ok;
    ok = testFatalRsq() && ok;
    ok = expectFatal([] {
             DosageMap::readMachFilter("no_such_dir/ids.txt", "", "");
         },
                     "Error: cannot open the file [no_such_dir/ids.txt] to read.\n"
                     "An error occurs, please check the options or data\n",
                     "missing filter file") &&
         ok;
    ok = expectFatal([] {
             readBeagleValues("rsX A G 0 1 2\n", {"rs0"}, {1}, {1, 1, 1}, 1, 3);
         },
                     "Error: the 1 th SNP [rs0] in the summary file doesn't match to that in the dosage file.\n\n"
                     "An error occurs, please check the options or data\n",
                     "BEAGLE SNP name mismatch") &&
         ok;
#endif
    return ok ? 0 : 1;
}
