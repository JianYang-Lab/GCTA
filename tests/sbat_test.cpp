#include "analysis/fastbat/SBAT.h"

#include <Eigen/Dense>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <sstream>
#include <cstdlib>
#include <string>
#include <sys/types.h>
#include <system_error>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool check(bool condition, const std::string& message) {
    return check(condition, message.c_str());
}

bool close(double actual, double expected) {
    return std::abs(actual - expected) < 2e-5 * std::max(1.0, std::abs(expected));
}

std::string fastBATOutput(const std::vector<SBAT::SetRecord>& records) {
    std::ostringstream out;
    SBAT::writeFastBAT(out, records);
    return out.str();
}

std::string geneFastBATOutput(const std::vector<SBAT::GeneRecord>& records) {
    std::ostringstream out;
    SBAT::writeGeneFastBAT(out, records);
    return out.str();
}

std::string segmentFastBATOutput(const std::vector<SBAT::SegmentRecord>& records) {
    std::ostringstream out;
    SBAT::writeSegmentFastBAT(out, records);
    return out.str();
}

std::string retainedSubsetOutput(const SBAT::RetainedSubset& subset) {
    std::ostringstream out;
    SBAT::writeRetainedSubset(out, subset);
    return out.str();
}

bool expectEqual(const std::string& actual, const std::string& expected,
                 const std::string& label) {
    if (actual == expected) return true;
    std::cerr << label << " differs\nexpected:\n[" << expected << "]\nactual:\n["
              << actual << "]" << std::endl;
    return false;
}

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
        const auto base = std::filesystem::temp_directory_path();
        const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; attempt++) {
            path = base / ("gcta_sbat_" + std::to_string(stamp) + "_" +
                           std::to_string(attempt));
            if (std::filesystem::create_directory(path)) return;
        }
        path.clear();
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
    bool valid() const {
        return !path.empty();
    }

    std::filesystem::path path;
};

bool writeFile(const std::filesystem::path& path, const std::string& contents) {
    std::ofstream output(path, std::ios::binary);
    output << contents;
    output.close();
    return check(static_cast<bool>(output), "could not write " + path.string());
}

class Capture {
  public:
    Capture() : previous(std::cout.rdbuf(output.rdbuf())) {
    }
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(previous);
    }
    std::string str() const {
        return output.str();
    }

  private:
    std::ostringstream output;
    std::streambuf* previous;
};

template <typename Callback>
std::string captureStdout(Callback callback) {
    Capture capture;
    callback();
    return capture.str();
}

std::string readingLog(const std::filesystem::path& path) {
    return "Reading physical positions of the genes from [" + path.string() + "].\n";
}

std::string successLogs(const std::filesystem::path& path, std::size_t count) {
    return readingLog(path) + "Physical positions of " + std::to_string(count) +
           " genes have been include.\n";
}

bool expectAnnotation(const SBAT::GeneAnnotation& annotation,
                      const std::vector<std::string>& names,
                      const std::vector<int>& chromosomes,
                      const std::vector<int>& starts, const std::vector<int>& ends,
                      const std::string& label) {
    bool ok = true;
    ok = check(annotation.names == names, label + " names differ") && ok;
    ok = check(annotation.chromosomes == chromosomes, label + " chromosomes differ") && ok;
    ok = check(annotation.starts == starts, label + " starts differ") && ok;
    ok = check(annotation.ends == ends, label + " ends differ") && ok;
    return ok;
}

#ifndef _WIN32
bool expectFatal(const std::filesystem::path& directory,
                 const std::function<void()>& action,
                 const std::string& expected, const std::string& label) {
    static int caseIndex = 0;
    const auto path = directory / ("fatal_" + std::to_string(processId()) + "_" + std::to_string(caseIndex++) + ".out");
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
    return expectEqual(stripAnsi(contents), expected, label + " diagnostic");
}
#endif

} // namespace

bool testWriteFastBAT() {
    const std::string header = "Set\tNo.SNPs\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP\n";
    const SBAT::SetRecord first{"setB", 2, 7.25, 0.025, 0.01, "rsB"};
    const SBAT::SetRecord omitted{"omitted", 0, 0.0, 2.0, 2.0, "na"};
    const SBAT::SetRecord boundary{"setA", 1, 4.0, 1.5, 0.5, "rsA"};
    const std::string rows =
        "setB\t2\t7.25\t0.025\t0.01\trsB\n"
        "setA\t1\t4\t1.5\t0.5\trsA\n";
    return check(fastBATOutput({first, omitted, boundary}) == header + rows,
                 "SBAT set output bytes, ordering, or pvalue filtering differ") &&
           check(fastBATOutput({}) == header, "SBAT empty set output differs");
}

bool testWriteGeneFastBAT() {
    const std::string header =
        "Gene\tChr\tStart\tEnd\tNo.SNPs\tSNP_start\tSNP_end\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP\n";
    const SBAT::GeneRecord first{"geneB", 2, 200, 300, 2, "rs2", "rs3", 8.5, 0.04, 0.02, "rs2"};
    const SBAT::GeneRecord omitted{"omitted", 0, 0, 0, 0, "NA", "NA", 0.0, 2.0, 2.0, "na"};
    const SBAT::GeneRecord boundary{"geneA", 1, 100, 150, 1, "rs0", "rs0", 4.0, 1.5, 0.5, "rs0"};
    const std::string rows =
        "geneB\t2\t200\t300\t2\trs2\trs3\t8.5\t0.04\t0.02\trs2\n"
        "geneA\t1\t100\t150\t1\trs0\trs0\t4\t1.5\t0.5\trs0\n";
    return check(geneFastBATOutput({first, omitted, boundary}) == header + rows,
                 "SBAT gene output bytes, ordering, or pvalue filtering differ") &&
           check(geneFastBATOutput({}) == header, "SBAT empty gene output differs");
}

bool testWriteSegmentFastBAT() {
    const std::string header = "Chr\tStart\tEnd\tNo.SNPs\tChisq(Obs)\tPvalue\tTopSNP.Pvalue\tTopSNP\n";
    const SBAT::SegmentRecord first{2, 200, 300, 2, 8.5, 0.04, 0.02, "rs2"};
    const SBAT::SegmentRecord omitted{0, 0, 0, 0, 0.0, 2.0, 2.0, "na"};
    const SBAT::SegmentRecord boundary{1, 100, 150, 1, 4.0, 1.5, 0.5, "rs0"};
    const std::string rows =
        "2\t200\t300\t2\t8.5\t0.04\t0.02\trs2\n"
        "1\t100\t150\t1\t4\t1.5\t0.5\trs0\n";
    return check(segmentFastBATOutput({first, omitted, boundary}) == header + rows,
                 "SBAT segment output bytes, ordering, or pvalue filtering differ") &&
           check(segmentFastBATOutput({}) == header, "SBAT empty segment output differs");
}

bool testWriteRetainedSubset() {
    return check(retainedSubsetOutput({"SEG2:100-200", {"rs3", "rs1"}}) ==
                     "SEG2:100-200\nrs3\nrs1\nEND\n\n",
                 "SBAT retained subset bytes or SNP ordering differ") &&
           check(retainedSubsetOutput({"empty", {}}) == "empty\nEND\n\n",
                 "SBAT empty retained subset differs");
}

bool testGeneMappingBoundaries() {
    const std::vector<SBAT::Locus> snps{
        {"rs100", 1, 100},
        {"rs200", 1, 200},
        {"rs300", 1, 300},
        {"rs400", 1, 400},
    };
    const std::vector<SBAT::GeneMapping> mappings = SBAT::mapGenes(snps, {
                                                                             {1, 100, 200},
                                                                             {1, 100, 250},
                                                                             {1, 50, 50},
                                                                             {1, 100, 500},
                                                                             {2, 100, 200},
                                                                             {1, 500, 100},
                                                                         },
                                                                   0);
    const std::vector<SBAT::GeneMapping> windowed = SBAT::mapGenes(snps, {{1, 90, 190}}, 10);
    return check(mappings.size() == 6, "SBAT gene mapping output size differs") &&
           check(mappings[0].start == "rs100" && mappings[0].end == "rs200",
                 "SBAT exact gene boundary matches differ") &&
           check(mappings[1].start == "rs100" && mappings[1].end == "rs200",
                 "SBAT nonexact end did not select the previous SNP") &&
           check(mappings[2].start == "rs100" && mappings[2].end == "NA",
                 "SBAT begin-iterator end mapping differs") &&
           check(mappings[3].start == "rs100" && mappings[3].end == "rs400",
                 "SBAT chromosome-end fallback differs") &&
           check(mappings[4].start == "NA" && mappings[4].end == "NA",
                 "SBAT missing-chromosome mapping differs") &&
           check(mappings[5].start == "NA" && mappings[5].end == "NA",
                 "SBAT start-NA short circuit differs") &&
           check(windowed.size() == 1 && windowed[0].start == "rs100" && windowed[0].end == "rs200",
                 "SBAT gene window arithmetic differs");
}

bool testGeneMappingChromosomeEnds() {
    const std::vector<SBAT::Locus> snps{
        {"chr1-first", 1, 100},
        {"chr1-transition", 1, 200},
        {"chr2-first", 2, 100},
        {"chr1-later", 1, 300},
        {"chr2-later", 2, 200},
        {"chr3-last", 3, 100},
    };
    const std::vector<SBAT::GeneMapping> mappings = SBAT::mapGenes(snps, {
                                                                             {2, 100, 500},
                                                                             {1, 100, 500},
                                                                             {3, 100, 500},
                                                                             {2, 100, 150},
                                                                         },
                                                                   0);
    return check(mappings.size() == 4, "SBAT repeated-chromosome mapping output size differs") &&
           check(mappings[0].start == "chr2-first" && mappings[0].end == "chr2-first" &&
                     mappings[1].start == "chr1-first" && mappings[1].end == "chr1-transition" &&
                     mappings[2].start == "chr3-last" && mappings[2].end == "chr3-last",
                 "SBAT output ordering or noncontiguous chromosome-end insertion differs") &&
           check(mappings[3].start == "chr2-first" && mappings[3].end == "chr1-later",
                 "SBAT previous-SNP decrement gained a chromosome guard");
}

bool testSegments() {
    std::vector<int> include(12);
    std::vector<int> chromosomes(25, 0);
    std::vector<int> positions(25, 0);
    const std::vector<int> inputPositions{
        1000,
        1001,
        1002,
        20000,
        20001,
        40000,
        100,
        101,
        102,
        70000,
        70001,
        70002,
    };
    for (int index = 0; index < 12; index++) {
        include[index] = 2 * (index + 1);
        chromosomes[include[index]] = index < 6 ? 1 : 2;
        positions[include[index]] = inputPositions[index];
    }
    const std::vector<SBAT::Segment> segments = SBAT::makeSegments(include, chromosomes, positions, 10000);
    const std::vector<std::vector<int>> expected{{0, 1, 2}, {3, 4}, {5}, {6, 7, 8}, {9, 10, 11}};
    if (!check(segments.size() == expected.size(), "SBAT segment count differs")) return false;
    const int numSegments = static_cast<int>(expected.size());
    for (int index = 0; index < numSegments; index++) {
        if (!check(segments[index].indices == expected[index], "SBAT segment indices differ") ||
            !check(segments[index].chromosome == (index < 3 ? 1 : 2), "SBAT segment chromosome differs") ||
            !check(segments[index].start == positions[include[expected[index].front()]] &&
                       segments[index].end == positions[include[expected[index].back()]],
                   "SBAT segment boundaries differ")) return false;
    }
    return true;
}

bool testSetTopSNP() {
    bool calculatorCalled = false;
    const SBAT::SetResult result = SBAT::evaluateSet(
        {2, 0, 1}, {"snp0", "snp1", "snp2"}, {0.05, 0.2, 0.05}, {2.0, 4.0, 1.0}, 1.0,
        [&calculatorCalled](const std::vector<int>& indices) {
            calculatorCalled = true;
            return SBAT::Result{Eigen::MatrixXf(), {0, 1, 2}, static_cast<int>(indices.size()), Eigen::VectorXd::Ones(3)};
        });
    return check(calculatorCalled && result.multiSNP, "SBAT set multi-SNP path differs") &&
           check(result.count == 3 && close(result.chisq, 7.0), "SBAT set initial count or chisq sum differs") &&
           check(close(result.topPvalue, 0.05) && result.topName == "snp2", "SBAT set top-SNP tie handling differs");
}

bool testSetSingleton() {
    bool calculatorCalled = false;
    const SBAT::SetResult result = SBAT::evaluateSet(
        {1}, {"snp0", "snp1"}, {0.1, 0.2}, {9.0, 4.0}, 0.9,
        [&calculatorCalled](const std::vector<int>&) {
            calculatorCalled = true;
            return SBAT::Result{Eigen::MatrixXf(), {}, 0, Eigen::VectorXd()};
        });
    return check(!calculatorCalled, "SBAT singleton called the lambda calculator") &&
           check(result.count == 1 && close(result.chisq, 4.0) && !result.multiSNP && result.subset.empty(),
                 "SBAT singleton result differs") &&
           check(close(result.pvalue, std::erfc(std::sqrt(2.0))), "SBAT singleton pvalue differs");
}

bool testSetPruning() {
    int calculatorCalls = 0;
    std::vector<int> calculatorIndices;
    const SBAT::SetResult result = SBAT::evaluateSet(
        {2, 0, 1}, {"snp0", "snp1", "snp2"}, {0.2, 0.3, 0.05}, {4.0, 9.0, 1.0}, 0.9,
        [&calculatorCalls, &calculatorIndices](const std::vector<int>& indices) {
            calculatorCalls++;
            calculatorIndices = indices;
            return SBAT::Result{Eigen::MatrixXf(), {0, 2}, 2, Eigen::VectorXd::Ones(2)};
        });
    return check(calculatorCalls == 1 && calculatorIndices == std::vector<int>({2, 0, 1}),
                 "SBAT pruned set lambda invocation differs") &&
           check(result.multiSNP && result.count == 2 && result.subset == std::vector<int>({0, 2}),
                 "SBAT pruned set count or subset differs") &&
           check(close(result.chisq, 10.0), "SBAT pruned set chisq differs") &&
           check(close(result.pvalue, 0.00689306), "SBAT pruned set pvalue differs");
}

bool testGeneAnnotationMixedSeparators(const std::filesystem::path& directory) {
    const auto path = directory / "mixed.genes";
    if (!writeFile(path, "1 1001 1002 GENE1\n2,2001,2002;GENE2\n3\t3001\t3002\tGENE3\n")) return false;

    SBAT::GeneAnnotation annotation;
    const std::string logs = captureStdout([&]() {
        annotation = SBAT::readGeneAnnotation(path.string());
    });
    bool ok = expectAnnotation(annotation, {"GENE1", "GENE2", "GENE3"}, {1, 2, 3},
                               {1001, 2001, 3001}, {1002, 2002, 3002}, "mixed separators");
    ok = expectEqual(logs, successLogs(path, 3), "mixed separator logs") && ok;
    return ok;
}

bool testGeneAnnotationAtoiPrefixes(const std::filesystem::path& directory) {
    const auto path = directory / "atoi.genes";
    if (!writeFile(path, "chr1x 12x 34x GENE4\n")) return false;

    SBAT::GeneAnnotation annotation;
    const std::string logs = captureStdout([&]() {
        annotation = SBAT::readGeneAnnotation(path.string());
    });
    bool ok = expectAnnotation(annotation, {"GENE4"}, {0}, {12}, {34}, "atoi prefixes");
    ok = expectEqual(logs, successLogs(path, 1), "atoi prefix logs") && ok;
    return ok;
}

bool testGeneAnnotationNegativeLargeNoNewline(const std::filesystem::path& directory) {
    const auto path = directory / "ranges.genes";
    if (!writeFile(path, "-1 -2147483648 -200 GENE5\n-2 2147483647 2147483647 GENE6")) return false;

    SBAT::GeneAnnotation annotation;
    const std::string logs = captureStdout([&]() {
        annotation = SBAT::readGeneAnnotation(path.string());
    });
    const int minimum = std::numeric_limits<int>::min();
    const int maximum = std::numeric_limits<int>::max();
    bool ok = expectAnnotation(annotation, {"GENE5", "GENE6"}, {-1, -2},
                               {minimum, maximum}, {-200, maximum}, "negative and large values");
    ok = expectEqual(logs, successLogs(path, 2), "negative and large value logs") && ok;
    return ok;
}

bool testGeneAnnotationBlankLine(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const auto path = directory / "blank.genes";
    if (!writeFile(path, "1 1001 1002 GENE1\n\n2 2001 2002 GENE2\n")) return false;
    const std::string expected = readingLog(path) +
                                 "Error: in line \"\".\n"
                                 "An error occurs, please check the options or data\n";
    return expectFatal(directory, [&]() { SBAT::readGeneAnnotation(path.string()); }, expected, "blank line");
#endif
}

bool testGeneAnnotationFieldCounts(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const auto shortPath = directory / "short.genes";
    const auto longPath = directory / "long.genes";
    if (!writeFile(shortPath, "1 1001 GENE\n")) return false;
    if (!writeFile(longPath, "1 1001 1002 GENE extra\n")) return false;
    const std::string shortExpected = readingLog(shortPath) +
                                      "Error: in line \"1 1001 GENE\".\n"
                                      "An error occurs, please check the options or data\n";
    const std::string longExpected = readingLog(longPath) +
                                     "Error: in line \"1 1001 1002 GENE extra\".\n"
                                     "An error occurs, please check the options or data\n";
    bool ok = expectFatal(directory, [&]() { SBAT::readGeneAnnotation(shortPath.string()); }, shortExpected, "three fields");
    ok = expectFatal(directory, [&]() { SBAT::readGeneAnnotation(longPath.string()); }, longExpected, "five fields") && ok;
    return ok;
#endif
}

bool testGeneAnnotationMissingFile(const std::filesystem::path& directory) {
#ifdef _WIN32
    (void)directory;
    return true;
#else
    const auto path = directory / "absent.genes";
    const std::string expected = "Error: cannot open the file [" + path.string() + "] to read.\n"
                                                                                   "An error occurs, please check the options or data\n";
    return expectFatal(directory, [&]() { SBAT::readGeneAnnotation(path.string()); }, expected, "missing file");
#endif
}

int main() {
    TempDirectory temporary;
    if (!temporary.valid()) {
        check(false, "temporary directory creation failed");
        return 1;
    }

    bool ok = true;
    ok = testGeneAnnotationMixedSeparators(temporary.path) && ok;
    ok = testGeneAnnotationAtoiPrefixes(temporary.path) && ok;
    ok = testGeneAnnotationNegativeLargeNoNewline(temporary.path) && ok;
    ok = testGeneAnnotationBlankLine(temporary.path) && ok;
    ok = testGeneAnnotationFieldCounts(temporary.path) && ok;
    ok = testGeneAnnotationMissingFile(temporary.path) && ok;
    if (!ok) return 1;
    if (!testWriteFastBAT() || !testWriteGeneFastBAT() || !testWriteSegmentFastBAT() ||
        !testWriteRetainedSubset() || !testGeneMappingBoundaries() || !testGeneMappingChromosomeEnds() ||
        !testSegments() || !testSetTopSNP() || !testSetSingleton() || !testSetPruning()) return 1;
    Eigen::MatrixXf genotypes(4, 3);
    genotypes.col(0) << 1.0f, -1.0f, 1.0f, -1.0f;
    genotypes.col(1) = genotypes.col(0);
    genotypes.col(2) << 1.0f, 1.0f, -1.0f, -1.0f;
    const SBAT::Result unpruned = SBAT::calculateLambda(genotypes, 1.0);
    if (!check(unpruned.count == 3 && unpruned.subset == std::vector<int>({0, 1, 2}),
               "SBAT unpruned subset differs") ||
        !check(unpruned.eigenvalues.size() == 3 && close(unpruned.eigenvalues[0], 0.0) &&
                   close(unpruned.eigenvalues[1], 1.0) && close(unpruned.eigenvalues[2], 2.0),
               "SBAT unpruned eigenvalues differ") ||
        !check(close(unpruned.correlation(0, 1), 1.0) && close(unpruned.correlation(0, 2), 0.0) &&
                   close(unpruned.correlation(1, 2), 0.0),
               "SBAT correlation matrix differs")) return 1;
    const std::vector<double> chisq{1.0, 2.0, 3.0};
    const SBAT::FastBATResult unprunedFastBAT = SBAT::evaluateFastBAT(chisq, 6.0, 1.0, unpruned);
    if (!check(close(unprunedFastBAT.chisq, 6.0) && close(unprunedFastBAT.pvalue, 0.1332937630924),
               "SBAT unpruned fastBAT result differs")) return 1;

    genotypes.col(1) = -genotypes.col(0);
    genotypes.col(2) = genotypes.col(0);
    const std::vector<int> removed = SBAT::removeCorrelated(genotypes.transpose() * genotypes, 0.9);
    if (!check(removed == std::vector<int>({1, 2}), "SBAT absolute-correlation removal differs")) return 1;
    const SBAT::Result pruned = SBAT::calculateLambda(genotypes, 0.9);
    const SBAT::FastBATResult prunedFastBAT = SBAT::evaluateFastBAT(chisq, 6.0, 0.9, pruned);
    return (check(pruned.count == 1 && pruned.subset == std::vector<int>({0}), "SBAT pruned subset differs") &&
            check(pruned.eigenvalues.size() == 1 && close(pruned.eigenvalues[0], 1.0),
                  "SBAT pruned eigenvalue differs") &&
            check(pruned.correlation.rows() == 3 && pruned.correlation.cols() == 3 &&
                      close(pruned.correlation(0, 1), -1.0) && close(pruned.correlation(0, 2), 1.0),
                  "SBAT original correlation matrix differs") &&
            check(close(prunedFastBAT.chisq, 1.0) && close(prunedFastBAT.pvalue, std::erfc(std::sqrt(0.5))),
                  "SBAT pruned fastBAT result differs"))
               ? 0
               : 1;
}
