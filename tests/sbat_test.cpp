#include "analysis/SBAT.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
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

bool close(double actual, double expected) {
    return std::abs(actual - expected) < 2e-5 * std::max(1.0, std::abs(expected));
}

std::string fastBATOutput(const std::vector<SBAT::SetRecord> &records) {
    std::ostringstream out;
    SBAT::writeFastBAT(out, records);
    return out.str();
}

std::string geneFastBATOutput(const std::vector<SBAT::GeneRecord> &records) {
    std::ostringstream out;
    SBAT::writeGeneFastBAT(out, records);
    return out.str();
}

std::string segmentFastBATOutput(const std::vector<SBAT::SegmentRecord> &records) {
    std::ostringstream out;
    SBAT::writeSegmentFastBAT(out, records);
    return out.str();
}

std::string retainedSubsetOutput(const SBAT::RetainedSubset &subset) {
    std::ostringstream out;
    SBAT::writeRetainedSubset(out, subset);
    return out.str();
}

}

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
        {"rs100", 1, 100}, {"rs200", 1, 200}, {"rs300", 1, 300}, {"rs400", 1, 400},
    };
    const std::vector<SBAT::GeneMapping> mappings = SBAT::mapGenes(snps, {
        {1, 100, 200},
        {1, 100, 250},
        {1, 50, 50},
        {1, 100, 500},
        {2, 100, 200},
        {1, 500, 100},
    }, 0);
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
    }, 0);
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
        1000, 1001, 1002, 20000, 20001, 40000, 100, 101, 102, 70000, 70001, 70002,
    };
    for(int index = 0; index < 12; index++) {
        include[index] = 2 * (index + 1);
        chromosomes[include[index]] = index < 6 ? 1 : 2;
        positions[include[index]] = inputPositions[index];
    }
    const std::vector<SBAT::Segment> segments = SBAT::makeSegments(include, chromosomes, positions, 10000);
    const std::vector<std::vector<int>> expected{{0, 1, 2}, {3, 4}, {5}, {6, 7, 8}, {9, 10, 11}};
    if(!check(segments.size() == expected.size(), "SBAT segment count differs")) return false;
    for(int index = 0; index < static_cast<int>(expected.size()); index++) {
        if(!check(segments[index].indices == expected[index], "SBAT segment indices differ") ||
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
        [&calculatorCalled](const std::vector<int> &indices) {
            calculatorCalled = true;
            return SBAT::Result{Eigen::MatrixXf(), {0, 1, 2}, static_cast<int>(indices.size()),
                                Eigen::VectorXd::Ones(3)};
        });
    return check(calculatorCalled && result.multiSNP, "SBAT set multi-SNP path differs") &&
        check(result.count == 3 && close(result.chisq, 7.0), "SBAT set initial count or chisq sum differs") &&
        check(close(result.topPvalue, 0.05) && result.topName == "snp2", "SBAT set top-SNP tie handling differs");
}

bool testSetSingleton() {
    bool calculatorCalled = false;
    const SBAT::SetResult result = SBAT::evaluateSet(
        {1}, {"snp0", "snp1"}, {0.1, 0.2}, {9.0, 4.0}, 0.9,
        [&calculatorCalled](const std::vector<int> &) {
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
        [&calculatorCalls, &calculatorIndices](const std::vector<int> &indices) {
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

int main() {
    if(!testWriteFastBAT() || !testWriteGeneFastBAT() || !testWriteSegmentFastBAT() ||
       !testWriteRetainedSubset() || !testGeneMappingBoundaries() || !testGeneMappingChromosomeEnds() ||
       !testSegments() || !testSetTopSNP() || !testSetSingleton() || !testSetPruning()) return 1;
    Eigen::MatrixXf genotypes(4, 3);
    genotypes.col(0) << 1.0f, -1.0f, 1.0f, -1.0f;
    genotypes.col(1) = genotypes.col(0);
    genotypes.col(2) << 1.0f, 1.0f, -1.0f, -1.0f;
    const SBAT::Result unpruned = SBAT::calculateLambda(genotypes, 1.0);
    if(!check(unpruned.count == 3 && unpruned.subset == std::vector<int>({0, 1, 2}),
              "SBAT unpruned subset differs") ||
       !check(unpruned.eigenvalues.size() == 3 && close(unpruned.eigenvalues[0], 0.0) &&
              close(unpruned.eigenvalues[1], 1.0) && close(unpruned.eigenvalues[2], 2.0),
              "SBAT unpruned eigenvalues differ") ||
       !check(close(unpruned.correlation(0, 1), 1.0) && close(unpruned.correlation(0, 2), 0.0) &&
              close(unpruned.correlation(1, 2), 0.0), "SBAT correlation matrix differs")) return 1;
    const std::vector<double> chisq{1.0, 2.0, 3.0};
    const SBAT::FastBATResult unprunedFastBAT = SBAT::evaluateFastBAT(chisq, 6.0, 1.0, unpruned);
    if(!check(close(unprunedFastBAT.chisq, 6.0) && close(unprunedFastBAT.pvalue, 0.1332937630924),
              "SBAT unpruned fastBAT result differs")) return 1;

    genotypes.col(1) = -genotypes.col(0);
    genotypes.col(2) = genotypes.col(0);
    const std::vector<int> removed = SBAT::removeCorrelated(genotypes.transpose() * genotypes, 0.9);
    if(!check(removed == std::vector<int>({1, 2}), "SBAT absolute-correlation removal differs")) return 1;
    const SBAT::Result pruned = SBAT::calculateLambda(genotypes, 0.9);
    const SBAT::FastBATResult prunedFastBAT = SBAT::evaluateFastBAT(chisq, 6.0, 0.9, pruned);
    return (check(pruned.count == 1 && pruned.subset == std::vector<int>({0}), "SBAT pruned subset differs") &&
        check(pruned.eigenvalues.size() == 1 && close(pruned.eigenvalues[0], 1.0),
              "SBAT pruned eigenvalue differs") &&
        check(pruned.correlation.rows() == 3 && pruned.correlation.cols() == 3 &&
              close(pruned.correlation(0, 1), -1.0) && close(pruned.correlation(0, 2), 1.0),
              "SBAT original correlation matrix differs") &&
        check(close(prunedFastBAT.chisq, 1.0) && close(prunedFastBAT.pvalue, std::erfc(std::sqrt(0.5))),
              "SBAT pruned fastBAT result differs")) ? 0 : 1;
}
