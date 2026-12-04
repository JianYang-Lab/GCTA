#include "analysis/cojo/COJO.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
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

bool close(double actual, double expected, double tolerance = 2e-5) {
    return std::abs(actual - expected) < tolerance * std::max(1.0, std::abs(expected));
}

std::string givenOutput(const std::vector<COJO::GivenRecord>& records) {
    std::ostringstream out;
    COJO::writeGiven(out, records);
    return out.str();
}

std::string conditionalOutput(const std::vector<COJO::ConditionalRecord>& records,
                              bool gcAdjusted, double pThreshold) {
    std::ostringstream out;
    COJO::writeConditional(out, records, gcAdjusted, pThreshold);
    return out.str();
}

std::string jointOutput(const std::vector<COJO::JointRecord>& records, bool gcAdjusted) {
    std::ostringstream out;
    COJO::writeJoint(out, records, gcAdjusted);
    return out.str();
}

template <typename Scalar>
std::string ldOutput(const std::vector<std::string>& names, const COJO::Matrix<Scalar>& correlation) {
    std::ostringstream out;
    COJO::writeLd(out, names, correlation);
    return out.str();
}

bool testPartitionGiven() {
    const std::vector<std::string> names{"rs0", "rs1", "rs2", "rs3", "rs4", "rs5"};
    const std::vector<int> include{4, 1, 5, 2, 0, 3};
    const std::vector<std::string> requested{"rs2", "rs5", "rs2", "missing", "rs4"};
    std::vector<int> given{99}, remaining{98};
    COJO::partitionGiven(requested, names, include, given, remaining);
    return check(given == std::vector<int>{0, 2, 3},
                 "COJO given partition did not follow include order or handle duplicate/unmatched IDs") &&
           check(remaining == std::vector<int>{1, 4, 5}, "COJO remaining partition order differs");
}

bool testWriteGiven() {
    const std::string header = "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp\n";
    const COJO::GivenRecord first{2, "rsB", 202, "G", 0.4, 2.5, 0.25, 0.02};
    const COJO::GivenRecord second{1, "rsA", 101, "A", 0.25, 1.5, 0.5, 0.01};
    const std::string rows =
        "2\trsB\t202\tG\t0.4\t2.5\t0.25\t0.02\n"
        "1\trsA\t101\tA\t0.25\t1.5\t0.5\t0.01\n";
    return check(givenOutput({first, second}) == header + rows,
                 "COJO given output bytes or row order differ") &&
           check(givenOutput({}) == header, "COJO given empty output differs");
}

bool testWriteConditional() {
    const std::string header =
        "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp\tn\tfreq_geno\tbC\tbC_se\tpC\n";
    const std::string gcHeader =
        "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp_GC\tn\tfreq_geno\tbC\tbC_se\tpC_GC\n";
    const COJO::ConditionalRecord record{
        1,
        "rs1",
        101,
        "A",
        0.25,
        1.5,
        0.5,
        0.01,
        1000,
        0.2,
        1.25,
        0.125,
        0.005,
    };
    const std::string row =
        "1\trs1\t101\tA\t0.25\t1.5\t0.5\t0.01\t1000\t0.2\t1.25\t0.125\t0.005\n";
    if (!check(conditionalOutput({record}, false, -1.0) == header + row,
               "COJO conditional non-GC output differs") ||
        !check(conditionalOutput({record}, true, -1.0) == gcHeader + row,
               "COJO conditional GC output differs")) return false;

    COJO::ConditionalRecord boundary = record;
    boundary.snp = "boundary";
    boundary.conditionalBeta = 2.5;
    boundary.conditionalSe = 0.25;
    boundary.conditionalP = 1.5;
    COJO::ConditionalRecord sentinel = record;
    sentinel.snp = "sentinel";
    sentinel.conditionalP = 2.0;
    const std::string boundaryRow =
        "1\tboundary\t101\tA\t0.25\t1.5\t0.5\t0.01\t1000\t0.2\t2.5\t0.25\t1.5\n";
    const std::string sentinelPrefix =
        "1\tsentinel\t101\tA\t0.25\t1.5\t0.5\t0.01\t1000\t0.2\t";
    if (!check(conditionalOutput({boundary, sentinel}, false, -1.0) ==
                   header + boundaryRow + sentinelPrefix + "NA\tNA\tNA\n",
               "COJO conditional default sentinel or 1.5 boundary differs")) return false;

    COJO::ConditionalRecord zero = record;
    zero.snp = "zero";
    zero.conditionalBeta = 3.5;
    zero.conditionalSe = 0.35;
    zero.conditionalP = 0.0;
    COJO::ConditionalRecord equal = record;
    equal.snp = "equal";
    equal.conditionalP = 0.05;
    const std::string zeroRow =
        "1\tzero\t101\tA\t0.25\t1.5\t0.5\t0.01\t1000\t0.2\t3.5\t0.35\t0\n";
    if (!check(conditionalOutput({zero, equal}, false, 0.05) == header + zeroRow,
               "COJO conditional restricted zero or equality behavior differs") ||
        !check(conditionalOutput({zero, equal}, false, 0.0) == header,
               "COJO conditional zero threshold did not write only the header") ||
        !check(conditionalOutput({sentinel}, false, 2.5) ==
                   header + sentinelPrefix + "1.25\t0.125\t2\n",
               "COJO conditional restricted sentinel was not numeric") ||
        !check(conditionalOutput({}, true, -1.0) == gcHeader,
               "COJO conditional empty input differs")) return false;
    return true;
}

bool testWriteJoint() {
    const std::string header =
        "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp\tn\tfreq_geno\tbJ\tbJ_se\tpJ\tLD_r\n";
    const std::string gcHeader =
        "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp_GC\tn\tfreq_geno\tbJ\tbJ_se\tpJ_GC\tLD_r\n";
    const COJO::JointRecord first{
        2,
        "rsB",
        202,
        "G",
        0.4,
        2.5,
        0.25,
        0.02,
        2000,
        0.3,
        1.75,
        0.125,
        0.005,
        0.75,
    };
    const COJO::JointRecord second{
        1,
        "rsA",
        101,
        "A",
        0.25,
        1.5,
        0.5,
        0.01,
        1000,
        0.2,
        1.25,
        0.0625,
        0.0025,
        0.875,
    };
    const std::string rows =
        "2\trsB\t202\tG\t0.4\t2.5\t0.25\t0.02\t2000\t0.3\t1.75\t0.125\t0.005\t0.75\n"
        "1\trsA\t101\tA\t0.25\t1.5\t0.5\t0.01\t1000\t0.2\t1.25\t0.0625\t0.0025\t0\n";
    return check(jointOutput({first, second}, false) == header + rows,
                 "COJO joint non-GC output differs") &&
           check(jointOutput({first, second}, true) == gcHeader + rows,
                 "COJO joint GC output differs") &&
           check(jointOutput({}, false) == header, "COJO joint empty output differs");
}

template <typename Scalar>
bool testSummaryMoments() {
    COJO::Vector<Scalar> frequency(4), beta(4), betaSe(4), originalN(4), genotypeVariance(4);
    frequency << 0.2, 0.35, 0.5, 0.75;
    beta << 0.4, -0.7, 1.2, 0.25;
    betaSe << 0.1, 0.2, 0.15, 0.3;
    originalN << 1000.0, 1200.0, 800.0, 1500.0;
    genotypeVariance << 0.38, 0.46, 0.51, 0.37;
    const COJO::Vector<Scalar> frequencyCopy = frequency, betaCopy = beta, betaSeCopy = betaSe;
    const COJO::Vector<Scalar> originalNCopy = originalN, genotypeVarianceCopy = genotypeVariance;
    const double phenotypicVariance = 1.37;
    COJO::Vector<Scalar> computedGenotypeVariance = COJO::Vector<Scalar>::Constant(5, Scalar(-1.0));
    COJO::Vector<Scalar> Nd = COJO::Vector<Scalar>::Constant(5, Scalar(-2.0));

    COJO::summaryMoments(frequency, beta, betaSe, originalN, genotypeVariance,
                         phenotypicVariance, true, computedGenotypeVariance, Nd);
    if (!check(computedGenotypeVariance.size() == 4 && Nd.size() == 4, "COJO actual summary moment sizes differ")) {
        return false;
    }
    for (int i = 0; i < 4; i++) {
        if (!check(computedGenotypeVariance[i] == genotypeVariance[i], "COJO actual MSX is not an exact copy") ||
            !check(Nd[i] == originalN[i], "COJO actual Nd is not an exact copy")) return false;
    }

    computedGenotypeVariance = COJO::Vector<Scalar>::Constant(7, Scalar(-3.0));
    Nd = COJO::Vector<Scalar>::Constant(7, Scalar(-4.0));
    COJO::summaryMoments(frequency, beta, betaSe, originalN, genotypeVariance,
                         phenotypicVariance, false, computedGenotypeVariance, Nd);
    if (!check(computedGenotypeVariance.size() == 4 && Nd.size() == 4, "COJO nonactual summary moment sizes differ")) {
        return false;
    }
    for (int i = 0; i < 4; i++) {
        const Scalar expectedGenotypeVariance = Scalar(2.0) * frequency[i] * (Scalar(1.0) - frequency[i]);
        const Scalar expectedNd = (phenotypicVariance - expectedGenotypeVariance * beta[i] * beta[i]) /
                                      (expectedGenotypeVariance * betaSe[i] * betaSe[i]) +
                                  1;
        if (!check(computedGenotypeVariance[i] == expectedGenotypeVariance, "COJO nonactual MSX differs from its direct oracle") ||
            !check(Nd[i] == expectedNd, "COJO nonactual Nd differs from its direct oracle")) return false;
    }
    return check((frequency.array() == frequencyCopy.array()).all() &&
                     (beta.array() == betaCopy.array()).all() &&
                     (betaSe.array() == betaSeCopy.array()).all() &&
                     (originalN.array() == originalNCopy.array()).all() &&
                     (genotypeVariance.array() == genotypeVarianceCopy.array()).all(),
                 "COJO summary moments modified an input");
}

template <typename Scalar>
bool testWriteLd() {
    COJO::Matrix<Scalar> correlation(2, 2);
    correlation << Scalar(1.0), Scalar(0.25), Scalar(0.5), Scalar(1.0);
    const std::string expected =
        "SNP\trsB\trsA\t\n"
        "rsB\t1\t0.25\t\n"
        "rsA\t0.5\t1\t\n";
    COJO::Matrix<Scalar> single(1, 1);
    single << Scalar(0.125);
    const COJO::Matrix<Scalar> empty(0, 0);
    return check(ldOutput({"rsB", "rsA"}, correlation) == expected,
                 "COJO LD matrix output differs") &&
           check(ldOutput({"only"}, single) == "SNP\tonly\t\nonly\t0.125\t\n",
                 "COJO one-SNP LD output differs") &&
           check(ldOutput({}, empty) == "SNP\t\n", "COJO empty LD output differs");
}

template <typename Scalar>
bool matches(const COJO::Sparse<Scalar>& matrix, const COJO::Matrix<Scalar>& expected, bool lower) {
    if (matrix.rows() != expected.rows() || matrix.cols() != expected.cols()) return false;
    const int numColumns = static_cast<int>(expected.cols());
    const int numRows = static_cast<int>(expected.rows());
    for (int j = 0; j < numColumns; j++) {
        for (int i = 0; i < numRows; i++) {
            if (lower && i < j) continue;
            if (!close(matrix.coeff(i, j), expected(i, j))) return false;
        }
    }
    return true;
}

template <typename Scalar>
bool sameSparse(const COJO::Sparse<Scalar>& actual, const COJO::Sparse<Scalar>& expected) {
    if (actual.rows() != expected.rows() || actual.cols() != expected.cols() ||
        actual.nonZeros() != expected.nonZeros()) return false;
    const int numColumns = static_cast<int>(expected.cols());
    for (int j = 0; j <= numColumns; j++) {
        if (actual.outerIndexPtr()[j] != expected.outerIndexPtr()[j]) return false;
    }
    const int numNonZeros = static_cast<int>(expected.nonZeros());
    for (int k = 0; k < numNonZeros; k++) {
        if (actual.innerIndexPtr()[k] != expected.innerIndexPtr()[k] ||
            actual.valuePtr()[k] != expected.valuePtr()[k]) return false;
    }
    return true;
}

template <typename Scalar>
struct SparseFixture {
    COJO::Vector<Scalar> Nd, genotypeVariance, referenceGenotypeVariance;
    std::vector<int> include, chromosomes, positions;
    std::vector<COJO::Vector<Scalar>> genotypes;
    std::vector<int> reads;
    COJO::GenotypeReader<Scalar> reader;

    SparseFixture() : Nd(8), genotypeVariance(8), referenceGenotypeVariance(8),
                      include{2, 4, 6, 1, 3, 5, 0, 7},
                      chromosomes{3, 2, 1, 1, 1, 1, 1, 1},
                      positions{500, 1200, 1000, 2500, 1500, 3000, 2000, 5000},
                      genotypes(8, COJO::Vector<Scalar>(4)),
                      reader([this](int index) {
                          reads.push_back(index);
                          return genotypes[index];
                      }) {
        Nd << 100.0, 200.0, 150.0, 300.0, 50.0, 250.0, 400.0, 120.0;
        genotypeVariance << 2.0, 0.5, 3.0, 1.5, 1.0, 2.5, 0.75, 4.0;
        referenceGenotypeVariance << 1.0, 2.0, 1.5, 1.0, 2.0, 1.0, 3.0, 2.5;
        genotypes[0] << 1.0, -1.0, 1.0, -1.0;
        genotypes[1] << 1.0, 1.0, 1.0, -1.0;
        genotypes[2] << -1.0, -1.0, 1.0, 1.0;
        genotypes[3] << 1.0, 1.0, 1.0, 1.0;
        genotypes[4] << 0.0, 1.0, -1.0, 0.0;
        genotypes[5] << 1.0, 0.0, 0.0, -1.0;
        genotypes[6] << 2.0, -2.0, 1.0, -1.0;
        genotypes[7] << -1.0, 2.0, -1.0, 2.0;
    }
};

template <typename Scalar>
bool testInitializeB() {
    SparseFixture<Scalar> fixture;
    COJO::Sparse<Scalar> ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd;
    COJO::Vector<Scalar> genotypeVarianceSampleSize;
    const COJO::SparseInput<Scalar> input{
        fixture.Nd,
        fixture.genotypeVariance,
        fixture.referenceGenotypeVariance,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        false,
        0.9,
        fixture.reader,
    };
    if (!check(COJO::initializeB(input, {0, 1, 2, 3, 4}, ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize),
               "COJO B initialization failed")) return false;
    if (!check(fixture.reads == std::vector<int>{0, 1, 1, 2, 2, 4, 3, 4},
               "COJO B reader calls differ")) return false;

    COJO::Matrix<Scalar> expectedB = COJO::Matrix<Scalar>::Zero(5, 5);
    expectedB(0, 0) = 1.0;
    expectedB(1, 1) = 2.0;
    expectedB(2, 2) = 1.5;
    expectedB(3, 3) = 1.0;
    expectedB(4, 4) = 2.0;
    expectedB(1, 0) = expectedB(0, 1) = 0.5;
    expectedB(2, 1) = expectedB(1, 2) = -0.5;
    expectedB(4, 2) = expectedB(2, 4) = -0.5;

    COJO::Matrix<Scalar> expectedSampleSizeWeightedLd = COJO::Matrix<Scalar>::Zero(5, 5);
    expectedSampleSizeWeightedLd(0, 0) = 200.0;
    expectedSampleSizeWeightedLd(1, 1) = 100.0;
    expectedSampleSizeWeightedLd(2, 2) = 450.0;
    expectedSampleSizeWeightedLd(3, 3) = 450.0;
    expectedSampleSizeWeightedLd(4, 4) = 50.0;
    expectedSampleSizeWeightedLd(1, 0) = expectedSampleSizeWeightedLd(0, 1) = 50.0 * std::sqrt(0.5);
    expectedSampleSizeWeightedLd(2, 1) = expectedSampleSizeWeightedLd(1, 2) = -75.0 * std::sqrt(0.5);
    expectedSampleSizeWeightedLd(4, 2) = expectedSampleSizeWeightedLd(2, 4) = -25.0;

    const COJO::Matrix<Scalar> expected_b_i = expectedB.inverse();
    const COJO::Matrix<Scalar> expectedInverseSampleSizeWeightedLd = expectedSampleSizeWeightedLd.inverse();
    if (!check(matches(ldMatrix, expectedB, true), "COJO B matrix differs") ||
        !check(matches(sampleSizeWeightedLd, expectedSampleSizeWeightedLd, true), "COJO B_N matrix differs") ||
        !check(matches(inverseLd, expected_b_i, false), "COJO B inverse differs") ||
        !check(matches(inverseSampleSizeWeightedLd, expectedInverseSampleSizeWeightedLd, false), "COJO B_N inverse differs")) return false;
    for (int i = 0; i < 5; i++) {
        if (!check(close(genotypeVarianceSampleSize[i], expectedSampleSizeWeightedLd(i, i)), "COJO D_N differs")) return false;
    }

    fixture.reads.clear();
    const COJO::SparseInput<Scalar> actualInput{
        fixture.Nd,
        fixture.genotypeVariance,
        fixture.referenceGenotypeVariance,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        true,
        0.9,
        fixture.reader,
    };
    if (!check(COJO::initializeB(actualInput, {0, 1, 2, 3}, ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize),
               "COJO actual B initialization failed")) return false;
    if (!check(fixture.reads == std::vector<int>{0, 1, 2, 3, 1, 2, 3, 2, 3, 3},
               "COJO actual B reader calls differ")) return false;

    COJO::Matrix<Scalar> actualB = COJO::Matrix<Scalar>::Zero(4, 4);
    actualB(0, 0) = 1.0;
    actualB(1, 1) = 2.0;
    actualB(2, 2) = 1.5;
    actualB(3, 3) = 1.0;
    actualB(1, 0) = actualB(0, 1) = 0.5;
    actualB(2, 1) = actualB(1, 2) = -0.5;
    actualB(3, 1) = actualB(1, 3) = 0.5;

    COJO::Matrix<Scalar> actualSampleSizeWeightedLd = COJO::Matrix<Scalar>::Zero(4, 4);
    actualSampleSizeWeightedLd(0, 0) = 200.0;
    actualSampleSizeWeightedLd(1, 1) = 100.0;
    actualSampleSizeWeightedLd(2, 2) = 450.0;
    actualSampleSizeWeightedLd(3, 3) = 450.0;
    actualSampleSizeWeightedLd(1, 0) = actualSampleSizeWeightedLd(0, 1) = 50.0 * std::sqrt(0.5);
    actualSampleSizeWeightedLd(2, 1) = actualSampleSizeWeightedLd(1, 2) = -75.0 * std::sqrt(0.5);
    actualSampleSizeWeightedLd(3, 1) = actualSampleSizeWeightedLd(1, 3) = 100.0 * std::sqrt(0.375);

    const COJO::Matrix<Scalar> actual_b_i = actualB.inverse();
    const COJO::Matrix<Scalar> actualInverseSampleSizeWeightedLd = actualSampleSizeWeightedLd.inverse();
    if (!check(matches(ldMatrix, actualB, true), "COJO actual B matrix differs") ||
        !check(matches(sampleSizeWeightedLd, actualSampleSizeWeightedLd, true), "COJO actual B_N matrix differs") ||
        !check(matches(inverseLd, actual_b_i, false), "COJO actual B inverse differs") ||
        !check(matches(inverseSampleSizeWeightedLd, actualInverseSampleSizeWeightedLd, false), "COJO actual B_N inverse differs")) return false;
    for (int i = 0; i < 4; i++) {
        if (!check(close(genotypeVarianceSampleSize[i], actualSampleSizeWeightedLd(i, i)), "COJO actual D_N differs")) return false;
    }

    COJO::Vector<Scalar> degenerate_msx_b = fixture.referenceGenotypeVariance;
    degenerate_msx_b[1] = degenerate_msx_b[0];
    std::vector<COJO::Vector<Scalar>> degenerateGenotypes(2, COJO::Vector<Scalar>(4));
    degenerateGenotypes[0] << 1.0, -1.0, 1.0, -1.0;
    degenerateGenotypes[1] = degenerateGenotypes[0];
    const COJO::GenotypeReader<Scalar> degenerateReader = [&](int index) {
        return degenerateGenotypes[index];
    };
    const COJO::SparseInput<Scalar> degenerateInput{
        fixture.Nd,
        fixture.genotypeVariance,
        degenerate_msx_b,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        false,
        0.9,
        degenerateReader,
    };
    if (!check(!COJO::initializeB(degenerateInput, {0, 1}, ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize),
               "COJO duplicate B was accepted")) return false;
    degenerateGenotypes[1] << 1.0, -1.0, 1.0, -0.9;
    if (!check(!COJO::initializeB(degenerateInput, {0, 1}, ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize),
               "COJO collinear B was accepted")) return false;

    fixture.reads.clear();
    if (!check(COJO::initializeB(input, {0, 1, 2, 3, 4}, ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize),
               "COJO B reinitialization failed")) return false;
    return check(fixture.reads == std::vector<int>{0, 1, 1, 2, 2, 4, 3, 4},
                 "COJO B repeated reader calls differ") &&
           check(matches(ldMatrix, expectedB, true), "COJO repeated B matrix differs") &&
           check(matches(sampleSizeWeightedLd, expectedSampleSizeWeightedLd, true), "COJO repeated B_N matrix differs") &&
           check(matches(inverseLd, expected_b_i, false), "COJO repeated B inverse differs") &&
           check(matches(inverseSampleSizeWeightedLd, expectedInverseSampleSizeWeightedLd, false), "COJO repeated B_N inverse differs");
}

template <typename Scalar>
bool testInitializeZ() {
    SparseFixture<Scalar> fixture;
    COJO::Sparse<Scalar> referenceLd, sampleSizeWeightedReferenceLd;
    const COJO::SparseInput<Scalar> input{
        fixture.Nd,
        fixture.genotypeVariance,
        fixture.referenceGenotypeVariance,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        false,
        0.9,
        fixture.reader,
    };
    COJO::initializeZ(input, {0, 1, 2, 3}, referenceLd, sampleSizeWeightedReferenceLd);
    if (!check(fixture.reads == std::vector<int>{0, 1, 1, 0, 2, 2, 1, 3, 4, 2, 5, 6, 7},
               "COJO Z reader calls differ")) return false;

    COJO::Matrix<Scalar> expectedZ = COJO::Matrix<Scalar>::Zero(4, 8);
    expectedZ(1, 0) = 0.5;
    expectedZ(0, 1) = 0.5;
    expectedZ(2, 1) = -0.5;
    expectedZ(1, 2) = -0.5;
    expectedZ(2, 4) = -0.5;

    COJO::Matrix<Scalar> expectedSampleSizeWeightedReferenceLd = COJO::Matrix<Scalar>::Zero(4, 8);
    expectedSampleSizeWeightedReferenceLd(1, 0) = 50.0 * std::sqrt(0.5);
    expectedSampleSizeWeightedReferenceLd(0, 1) = 50.0 * std::sqrt(0.5);
    expectedSampleSizeWeightedReferenceLd(2, 1) = -75.0 * std::sqrt(0.5);
    expectedSampleSizeWeightedReferenceLd(1, 2) = -75.0 * std::sqrt(0.5);
    expectedSampleSizeWeightedReferenceLd(2, 4) = -25.0;

    if (!check(matches(referenceLd, expectedZ, false), "COJO Z matrix differs") ||
        !check(matches(sampleSizeWeightedReferenceLd, expectedSampleSizeWeightedReferenceLd, false), "COJO Z_N matrix differs")) return false;

    fixture.reads.clear();
    const COJO::SparseInput<Scalar> actualInput{
        fixture.Nd,
        fixture.genotypeVariance,
        fixture.referenceGenotypeVariance,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        true,
        0.9,
        fixture.reader,
    };
    COJO::initializeZ(actualInput, {0, 1, 2, 3}, referenceLd, sampleSizeWeightedReferenceLd);
    std::vector<int> expectedReads;
    for (int j = 0; j < 8; j++) {
        expectedReads.push_back(j);
        expectedReads.push_back(0);
        expectedReads.push_back(1);
        expectedReads.push_back(2);
        expectedReads.push_back(3);
    }
    if (!check(fixture.reads == expectedReads, "COJO actual Z reader calls differ")) return false;

    COJO::Matrix<Scalar> actualZ = COJO::Matrix<Scalar>::Zero(4, 8);
    actualZ(0, 0) = 1.0;
    actualZ(0, 1) = 0.5;
    actualZ(0, 4) = -0.5;
    actualZ(0, 5) = 0.5;
    actualZ(0, 6) = 1.5;
    actualZ(0, 7) = -1.5;
    actualZ(1, 0) = 0.5;
    actualZ(1, 1) = 1.0;
    actualZ(1, 2) = -0.5;
    actualZ(1, 3) = 0.5;
    actualZ(1, 5) = 0.5;
    actualZ(1, 6) = 0.5;
    actualZ(1, 7) = -0.5;
    actualZ(2, 1) = -0.5;
    actualZ(2, 2) = 1.0;
    actualZ(2, 4) = -0.5;
    actualZ(2, 5) = -0.5;
    actualZ(3, 1) = 0.5;
    actualZ(3, 3) = 1.0;
    actualZ(3, 7) = 0.5;

    COJO::Matrix<Scalar> actualSampleSizeWeightedReferenceLd = actualZ;
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 8; j++) {
            actualSampleSizeWeightedReferenceLd(i, j) = actualZ(i, j) * std::min(fixture.Nd[i], fixture.Nd[j]) *
                                                        std::sqrt(fixture.genotypeVariance[i] * fixture.genotypeVariance[j] / (fixture.referenceGenotypeVariance[i] * fixture.referenceGenotypeVariance[j]));
        }
    }
    return check(matches(referenceLd, actualZ, false), "COJO actual Z matrix differs") &&
           check(matches(sampleSizeWeightedReferenceLd, actualSampleSizeWeightedReferenceLd, false), "COJO actual Z_N matrix differs");
}

template <typename Scalar>
bool testInsertBAndZ() {
    SparseFixture<Scalar> fixture;
    const COJO::SparseInput<Scalar> input{
        fixture.Nd,
        fixture.genotypeVariance,
        fixture.referenceGenotypeVariance,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        true,
        0.9,
        fixture.reader,
    };
    COJO::Sparse<Scalar> ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, referenceLd, sampleSizeWeightedReferenceLd;
    COJO::Vector<Scalar> genotypeVarianceSampleSize;
    if (!check(COJO::initializeB(input, {0, 2}, ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize),
               "COJO insertion base B initialization failed")) return false;
    COJO::initializeZ(input, {0, 2}, referenceLd, sampleSizeWeightedReferenceLd);
    int collinearRemovals = 0;
    COJO::SparseInsertionState<Scalar> state{
        ldMatrix,
        sampleSizeWeightedLd,
        inverseLd,
        inverseSampleSizeWeightedLd,
        genotypeVarianceSampleSize,
        referenceLd,
        sampleSizeWeightedReferenceLd,
        collinearRemovals,
    };
    if (!check(COJO::insertBAndZ(input, {0, 2}, 1, state),
               "COJO B and Z insertion failed")) return false;

    COJO::Sparse<Scalar> expectedB, expectedSampleSizeWeightedLd, expected_b_i, expectedInverseSampleSizeWeightedLd, expectedZ, expectedSampleSizeWeightedReferenceLd;
    COJO::Vector<Scalar> expectedGenotypeVarianceSampleSize;
    if (!check(COJO::initializeB(input, {0, 1, 2}, expectedB, expectedSampleSizeWeightedLd, expected_b_i,
                                 expectedInverseSampleSizeWeightedLd, expectedGenotypeVarianceSampleSize),
               "COJO full B initialization failed")) return false;
    COJO::initializeZ(input, {0, 1, 2}, expectedZ, expectedSampleSizeWeightedReferenceLd);
    const COJO::Matrix<Scalar> expected_b_dense(expectedB);
    const COJO::Matrix<Scalar> expectedSampleSizeWeightedLdDense(expectedSampleSizeWeightedLd);
    const COJO::Matrix<Scalar> expected_b_i_dense(expected_b_i);
    const COJO::Matrix<Scalar> expectedInverseSampleSizeWeightedLdDense(expectedInverseSampleSizeWeightedLd);
    const COJO::Matrix<Scalar> expected_z_dense(expectedZ);
    const COJO::Matrix<Scalar> expectedSampleSizeWeightedReferenceLdDense(expectedSampleSizeWeightedReferenceLd);
    if (!check(collinearRemovals == 0, "COJO insertion counted a collinearity removal") ||
        !check(matches(ldMatrix, expected_b_dense, true), "COJO inserted B matrix differs") ||
        !check(matches(sampleSizeWeightedLd, expectedSampleSizeWeightedLdDense, true), "COJO inserted B_N matrix differs") ||
        !check(matches(inverseLd, expected_b_i_dense, false), "COJO inserted B inverse differs") ||
        !check(matches(inverseSampleSizeWeightedLd, expectedInverseSampleSizeWeightedLdDense, false), "COJO inserted B_N inverse differs")) return false;
    if (!check(genotypeVarianceSampleSize.size() == expectedGenotypeVarianceSampleSize.size(), "COJO inserted D_N size differs")) return false;
    const int numVariances =
        static_cast<int>(genotypeVarianceSampleSize.size());
    for (int i = 0; i < numVariances; i++) {
        if (!check(close(genotypeVarianceSampleSize[i], expectedGenotypeVarianceSampleSize[i]), "COJO inserted D_N differs")) return false;
    }
    return check(matches(referenceLd, expected_z_dense, false), "COJO inserted Z matrix differs") &&
           check(matches(sampleSizeWeightedReferenceLd, expectedSampleSizeWeightedReferenceLdDense, false), "COJO inserted Z_N matrix differs");
}

template <typename Scalar>
bool testInsertBAndZCollinearFailure() {
    SparseFixture<Scalar> fixture;
    const COJO::SparseInput<Scalar> input{
        fixture.Nd,
        fixture.genotypeVariance,
        fixture.referenceGenotypeVariance,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        true,
        0.9,
        fixture.reader,
    };
    COJO::Sparse<Scalar> ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, referenceLd, sampleSizeWeightedReferenceLd;
    COJO::Vector<Scalar> genotypeVarianceSampleSize;
    if (!check(COJO::initializeB(input, {0, 2}, ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize),
               "COJO failed insertion base B initialization failed")) return false;
    COJO::initializeZ(input, {0, 2}, referenceLd, sampleSizeWeightedReferenceLd);
    const COJO::Sparse<Scalar> oldB(ldMatrix), oldSampleSizeWeightedLd(sampleSizeWeightedLd), oldInverseSampleSizeWeightedLd(inverseSampleSizeWeightedLd), oldZ(referenceLd), oldSampleSizeWeightedReferenceLd(sampleSizeWeightedReferenceLd);
    const COJO::Vector<Scalar> oldGenotypeVarianceSampleSize(genotypeVarianceSampleSize);
    int collinearRemovals = 0;
    COJO::SparseInsertionState<Scalar> state{
        ldMatrix,
        sampleSizeWeightedLd,
        inverseLd,
        inverseSampleSizeWeightedLd,
        genotypeVarianceSampleSize,
        referenceLd,
        sampleSizeWeightedReferenceLd,
        collinearRemovals,
    };
    const COJO::SparseInput<Scalar> failingInput{
        fixture.Nd,
        fixture.genotypeVariance,
        fixture.referenceGenotypeVariance,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        true,
        -1.0,
        fixture.reader,
    };
    if (!check(!COJO::insertBAndZ(failingInput, {0, 2}, 1, state),
               "COJO collinear insertion was accepted")) return false;

    COJO::Sparse<Scalar> attemptB, attempt_b_n, attempt_b_i, attempt_b_n_i;
    COJO::Vector<Scalar> attempt_d_n;
    if (!check(!COJO::initializeB(failingInput, {0, 1, 2}, attemptB, attempt_b_n, attempt_b_i,
                                  attempt_b_n_i, attempt_d_n),
               "COJO full collinear initialization was accepted")) return false;
    const COJO::Matrix<Scalar> attempt_b_i_dense(attempt_b_i);
    if (!check(collinearRemovals == 1, "COJO failed insertion did not increment the counter") ||
        !check(sameSparse(ldMatrix, oldB), "COJO failed insertion did not restore B") ||
        !check(sameSparse(sampleSizeWeightedLd, oldSampleSizeWeightedLd), "COJO failed insertion did not restore B_N") ||
        !check(inverseLd.rows() == 3 && inverseLd.cols() == 3, "COJO failed insertion did not resize B inverse") ||
        !check(matches(inverseLd, attempt_b_i_dense, false), "COJO failed insertion B inverse differs") ||
        !check(sameSparse(inverseSampleSizeWeightedLd, oldInverseSampleSizeWeightedLd), "COJO failed insertion changed B_N inverse") ||
        !check(sameSparse(referenceLd, oldZ), "COJO failed insertion changed Z") ||
        !check(sameSparse(sampleSizeWeightedReferenceLd, oldSampleSizeWeightedReferenceLd), "COJO failed insertion changed Z_N")) return false;
    if (!check(genotypeVarianceSampleSize.size() == oldGenotypeVarianceSampleSize.size(), "COJO failed insertion changed D_N size")) return false;
    const int numVariances =
        static_cast<int>(genotypeVarianceSampleSize.size());
    for (int i = 0; i < numVariances; i++) {
        if (!check(genotypeVarianceSampleSize[i] == oldGenotypeVarianceSampleSize[i], "COJO failed insertion changed D_N")) return false;
    }
    return true;
}

template <typename Scalar>
bool testInsertBAndZEmptyZ() {
    SparseFixture<Scalar> fixture;
    const COJO::SparseInput<Scalar> input{
        fixture.Nd,
        fixture.genotypeVariance,
        fixture.referenceGenotypeVariance,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        true,
        0.9,
        fixture.reader,
    };
    COJO::Sparse<Scalar> ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, referenceLd, sampleSizeWeightedReferenceLd;
    COJO::Vector<Scalar> genotypeVarianceSampleSize;
    if (!check(COJO::initializeB(input, {0, 2}, ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize),
               "COJO insertion without Z base B initialization failed")) return false;
    int collinearRemovals = 0;
    COJO::SparseInsertionState<Scalar> state{
        ldMatrix,
        sampleSizeWeightedLd,
        inverseLd,
        inverseSampleSizeWeightedLd,
        genotypeVarianceSampleSize,
        referenceLd,
        sampleSizeWeightedReferenceLd,
        collinearRemovals,
    };
    if (!check(COJO::insertBAndZ(input, {0, 2}, 1, state),
               "COJO insertion without Z failed")) return false;
    if (!check(collinearRemovals == 0, "COJO insertion without Z counted a collinearity removal") ||
        !check(referenceLd.rows() == 0 && referenceLd.cols() == 0 && referenceLd.nonZeros() == 0,
               "COJO insertion without Z changed Z") ||
        !check(sampleSizeWeightedReferenceLd.rows() == 0 && sampleSizeWeightedReferenceLd.cols() == 0 && sampleSizeWeightedReferenceLd.nonZeros() == 0,
               "COJO insertion without Z changed Z_N")) return false;

    COJO::Sparse<Scalar> expectedB, expectedSampleSizeWeightedLd, expected_b_i, expectedInverseSampleSizeWeightedLd;
    COJO::Vector<Scalar> expectedGenotypeVarianceSampleSize;
    if (!check(COJO::initializeB(input, {0, 1, 2}, expectedB, expectedSampleSizeWeightedLd, expected_b_i,
                                 expectedInverseSampleSizeWeightedLd, expectedGenotypeVarianceSampleSize),
               "COJO full B initialization without Z failed")) return false;
    const COJO::Matrix<Scalar> expected_b_dense(expectedB);
    const COJO::Matrix<Scalar> expectedSampleSizeWeightedLdDense(expectedSampleSizeWeightedLd);
    const COJO::Matrix<Scalar> expected_b_i_dense(expected_b_i);
    const COJO::Matrix<Scalar> expectedInverseSampleSizeWeightedLdDense(expectedInverseSampleSizeWeightedLd);
    if (!check(matches(ldMatrix, expected_b_dense, true), "COJO inserted B matrix without Z differs") ||
        !check(matches(sampleSizeWeightedLd, expectedSampleSizeWeightedLdDense, true), "COJO inserted B_N matrix without Z differs") ||
        !check(matches(inverseLd, expected_b_i_dense, false), "COJO inserted B inverse without Z differs") ||
        !check(matches(inverseSampleSizeWeightedLd, expectedInverseSampleSizeWeightedLdDense, false), "COJO inserted B_N inverse without Z differs")) return false;
    if (!check(genotypeVarianceSampleSize.size() == expectedGenotypeVarianceSampleSize.size(), "COJO inserted D_N size without Z differs")) return false;
    const int numVariances =
        static_cast<int>(genotypeVarianceSampleSize.size());
    for (int i = 0; i < numVariances; i++) {
        if (!check(close(genotypeVarianceSampleSize[i], expectedGenotypeVarianceSampleSize[i]), "COJO inserted D_N without Z differs")) return false;
    }
    return true;
}

template <typename Scalar>
bool testEraseBAndZ() {
    SparseFixture<Scalar> fixture;
    const COJO::SparseInput<Scalar> input{
        fixture.Nd,
        fixture.genotypeVariance,
        fixture.referenceGenotypeVariance,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        true,
        0.9,
        fixture.reader,
    };
    COJO::Sparse<Scalar> ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, referenceLd, sampleSizeWeightedReferenceLd;
    COJO::Vector<Scalar> genotypeVarianceSampleSize;
    const std::vector<int> selected{0, 1, 2, 3};
    if (!check(COJO::initializeB(input, selected, ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize),
               "COJO erasure base B initialization failed")) return false;
    COJO::initializeZ(input, selected, referenceLd, sampleSizeWeightedReferenceLd);
    fixture.reads.clear();
    COJO::SparseErasureState<Scalar> state{ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize, referenceLd, sampleSizeWeightedReferenceLd};
    COJO::eraseBAndZ(input, selected, 1, state);
    if (!check(fixture.reads.empty(), "COJO erasure read genotypes")) return false;

    COJO::Sparse<Scalar> expectedB, expectedSampleSizeWeightedLd, expected_b_i, expectedInverseSampleSizeWeightedLd, expectedZ, expectedSampleSizeWeightedReferenceLd;
    COJO::Vector<Scalar> expectedGenotypeVarianceSampleSize;
    const std::vector<int> retained{0, 2, 3};
    if (!check(COJO::initializeB(input, retained, expectedB, expectedSampleSizeWeightedLd, expected_b_i,
                                 expectedInverseSampleSizeWeightedLd, expectedGenotypeVarianceSampleSize),
               "COJO erasure full B initialization failed")) return false;
    COJO::initializeZ(input, retained, expectedZ, expectedSampleSizeWeightedReferenceLd);
    const COJO::Matrix<Scalar> expected_b_dense(expectedB), expectedSampleSizeWeightedLdDense(expectedSampleSizeWeightedLd);
    const COJO::Matrix<Scalar> expected_b_i_dense(expected_b_i), expectedInverseSampleSizeWeightedLdDense(expectedInverseSampleSizeWeightedLd);
    const COJO::Matrix<Scalar> expected_z_dense(expectedZ), expectedSampleSizeWeightedReferenceLdDense(expectedSampleSizeWeightedReferenceLd);
    if (!check(matches(ldMatrix, expected_b_dense, true), "COJO erased B matrix differs") ||
        !check(matches(sampleSizeWeightedLd, expectedSampleSizeWeightedLdDense, true), "COJO erased B_N matrix differs") ||
        !check(matches(inverseLd, expected_b_i_dense, false), "COJO erased B inverse differs") ||
        !check(matches(inverseSampleSizeWeightedLd, expectedInverseSampleSizeWeightedLdDense, false), "COJO erased B_N inverse differs") ||
        !check(matches(referenceLd, expected_z_dense, false), "COJO erased Z matrix differs") ||
        !check(matches(sampleSizeWeightedReferenceLd, expectedSampleSizeWeightedReferenceLdDense, false), "COJO erased Z_N matrix differs") ||
        !check(genotypeVarianceSampleSize.size() == expectedGenotypeVarianceSampleSize.size(), "COJO erased D_N size differs")) return false;
    const int numVariances =
        static_cast<int>(genotypeVarianceSampleSize.size());
    for (int i = 0; i < numVariances; i++) {
        if (!check(genotypeVarianceSampleSize[i] == expectedGenotypeVarianceSampleSize[i], "COJO erased D_N differs")) return false;
    }
    return true;
}

template <typename Scalar>
bool testEraseBAndZEmptyZ() {
    SparseFixture<Scalar> fixture;
    const COJO::SparseInput<Scalar> input{
        fixture.Nd,
        fixture.genotypeVariance,
        fixture.referenceGenotypeVariance,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        true,
        0.9,
        fixture.reader,
    };
    COJO::Sparse<Scalar> ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, referenceLd, sampleSizeWeightedReferenceLd;
    COJO::Vector<Scalar> genotypeVarianceSampleSize;
    const std::vector<int> selected{0, 1, 2};
    if (!check(COJO::initializeB(input, selected, ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize),
               "COJO erasure without Z base B initialization failed")) return false;
    const COJO::Sparse<Scalar> old_b_i(inverseLd), oldInverseSampleSizeWeightedLd(inverseSampleSizeWeightedLd);
    fixture.reads.clear();
    COJO::SparseErasureState<Scalar> state{ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize, referenceLd, sampleSizeWeightedReferenceLd};
    COJO::eraseBAndZ(input, selected, 1, state);
    if (!check(fixture.reads.empty(), "COJO erasure without Z read genotypes") ||
        !check(sameSparse(inverseLd, old_b_i), "COJO erasure without Z changed B inverse") ||
        !check(sameSparse(inverseSampleSizeWeightedLd, oldInverseSampleSizeWeightedLd), "COJO erasure without Z changed B_N inverse") ||
        !check(inverseLd.isCompressed() == old_b_i.isCompressed() &&
                   inverseSampleSizeWeightedLd.isCompressed() == oldInverseSampleSizeWeightedLd.isCompressed(),
               "COJO erasure without Z changed inverse compression") ||
        !check(referenceLd.rows() == 0 && referenceLd.cols() == 0 && referenceLd.nonZeros() == 0,
               "COJO erasure without Z changed Z") ||
        !check(sampleSizeWeightedReferenceLd.rows() == 0 && sampleSizeWeightedReferenceLd.cols() == 0 && sampleSizeWeightedReferenceLd.nonZeros() == 0,
               "COJO erasure without Z changed Z_N")) return false;

    COJO::Sparse<Scalar> expectedB, expectedSampleSizeWeightedLd, expected_b_i, expectedInverseSampleSizeWeightedLd;
    COJO::Vector<Scalar> expectedGenotypeVarianceSampleSize;
    if (!check(COJO::initializeB(input, {0, 2}, expectedB, expectedSampleSizeWeightedLd, expected_b_i,
                                 expectedInverseSampleSizeWeightedLd, expectedGenotypeVarianceSampleSize),
               "COJO erasure without Z full B initialization failed")) return false;
    const COJO::Matrix<Scalar> expected_b_dense(expectedB), expectedSampleSizeWeightedLdDense(expectedSampleSizeWeightedLd);
    if (!check(matches(ldMatrix, expected_b_dense, true), "COJO erased B matrix without Z differs") ||
        !check(matches(sampleSizeWeightedLd, expectedSampleSizeWeightedLdDense, true), "COJO erased B_N matrix without Z differs") ||
        !check(genotypeVarianceSampleSize.size() == expectedGenotypeVarianceSampleSize.size(), "COJO erased D_N size without Z differs")) return false;
    const int numVariances =
        static_cast<int>(genotypeVarianceSampleSize.size());
    for (int i = 0; i < numVariances; i++) {
        if (!check(genotypeVarianceSampleSize[i] == expectedGenotypeVarianceSampleSize[i], "COJO erased D_N without Z differs")) return false;
    }
    return true;
}

template <typename Scalar>
bool testEraseBAndZToEmpty() {
    SparseFixture<Scalar> fixture;
    const COJO::SparseInput<Scalar> input{
        fixture.Nd,
        fixture.genotypeVariance,
        fixture.referenceGenotypeVariance,
        fixture.include,
        fixture.chromosomes,
        fixture.positions,
        4,
        1000,
        true,
        0.9,
        fixture.reader,
    };
    COJO::Sparse<Scalar> ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, referenceLd, sampleSizeWeightedReferenceLd;
    COJO::Vector<Scalar> genotypeVarianceSampleSize;
    if (!check(COJO::initializeB(input, {0, 2}, ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize),
               "COJO repeated erasure base B initialization failed")) return false;
    COJO::initializeZ(input, {0, 2}, referenceLd, sampleSizeWeightedReferenceLd);
    fixture.reads.clear();
    COJO::SparseErasureState<Scalar> state{ldMatrix, sampleSizeWeightedLd, inverseLd, inverseSampleSizeWeightedLd, genotypeVarianceSampleSize, referenceLd, sampleSizeWeightedReferenceLd};
    COJO::eraseBAndZ(input, {0, 2}, 0, state);
    if (!check(fixture.reads.empty(), "COJO first repeated erasure read genotypes")) return false;

    COJO::Sparse<Scalar> expectedB, expectedSampleSizeWeightedLd, expected_b_i, expectedInverseSampleSizeWeightedLd, expectedZ, expectedSampleSizeWeightedReferenceLd;
    COJO::Vector<Scalar> expectedGenotypeVarianceSampleSize;
    if (!check(COJO::initializeB(input, {2}, expectedB, expectedSampleSizeWeightedLd, expected_b_i,
                                 expectedInverseSampleSizeWeightedLd, expectedGenotypeVarianceSampleSize),
               "COJO repeated erasure full B initialization failed")) return false;
    COJO::initializeZ(input, {2}, expectedZ, expectedSampleSizeWeightedReferenceLd);
    const COJO::Matrix<Scalar> expected_b_dense(expectedB), expectedSampleSizeWeightedLdDense(expectedSampleSizeWeightedLd);
    const COJO::Matrix<Scalar> expected_b_i_dense(expected_b_i), expectedInverseSampleSizeWeightedLdDense(expectedInverseSampleSizeWeightedLd);
    const COJO::Matrix<Scalar> expected_z_dense(expectedZ), expectedSampleSizeWeightedReferenceLdDense(expectedSampleSizeWeightedReferenceLd);
    if (!check(matches(ldMatrix, expected_b_dense, true), "COJO first repeated erasure B differs") ||
        !check(matches(sampleSizeWeightedLd, expectedSampleSizeWeightedLdDense, true), "COJO first repeated erasure B_N differs") ||
        !check(matches(inverseLd, expected_b_i_dense, false), "COJO first repeated erasure B inverse differs") ||
        !check(matches(inverseSampleSizeWeightedLd, expectedInverseSampleSizeWeightedLdDense, false), "COJO first repeated erasure B_N inverse differs") ||
        !check(matches(referenceLd, expected_z_dense, false), "COJO first repeated erasure Z differs") ||
        !check(matches(sampleSizeWeightedReferenceLd, expectedSampleSizeWeightedReferenceLdDense, false), "COJO first repeated erasure Z_N differs") ||
        !check(genotypeVarianceSampleSize.size() == 1 && genotypeVarianceSampleSize[0] == expectedGenotypeVarianceSampleSize[0],
               "COJO first repeated erasure D_N differs")) return false;

    fixture.reads.clear();
    COJO::eraseBAndZ(input, {2}, 2, state);
    return check(fixture.reads.empty(), "COJO final erasure read genotypes") &&
           check(ldMatrix.rows() == 0 && ldMatrix.cols() == 0 && ldMatrix.nonZeros() == 0,
                 "COJO final erasure B is not empty") &&
           check(sampleSizeWeightedLd.rows() == 0 && sampleSizeWeightedLd.cols() == 0 && sampleSizeWeightedLd.nonZeros() == 0,
                 "COJO final erasure B_N is not empty") &&
           check(inverseLd.rows() == 0 && inverseLd.cols() == 0 && inverseLd.nonZeros() == 0,
                 "COJO final erasure B inverse is not empty") &&
           check(inverseSampleSizeWeightedLd.rows() == 0 && inverseSampleSizeWeightedLd.cols() == 0 && inverseSampleSizeWeightedLd.nonZeros() == 0,
                 "COJO final erasure B_N inverse is not empty") &&
           check(genotypeVarianceSampleSize.size() == 0, "COJO final erasure D_N is not empty") &&
           check(referenceLd.rows() == 0 && referenceLd.cols() == 0 && referenceLd.nonZeros() == 0,
                 "COJO final erasure Z dimensions differ") &&
           check(sampleSizeWeightedReferenceLd.rows() == 0 && sampleSizeWeightedReferenceLd.cols() == 0 && sampleSizeWeightedReferenceLd.nonZeros() == 0,
                 "COJO final erasure Z_N dimensions differ");
}

template <typename Scalar>
COJO::Sparse<Scalar> identity(int size) {
    COJO::Sparse<Scalar> matrix(size, size);
    matrix.setIdentity();
    return matrix;
}

template <typename Scalar>
COJO::Sparse<Scalar> zMatrix(bool normalized) {
    COJO::Sparse<Scalar> matrix(1, 2);
    matrix.insert(0, 1) = normalized ? 0.5 : 0.25;
    matrix.finalize();
    return matrix;
}

template <typename Scalar>
bool testLD() {
    COJO::Sparse<Scalar> ldMatrix(2, 2);
    ldMatrix.insert(1, 0) = 1.5;
    ldMatrix.finalize();
    COJO::Vector<Scalar> variances(2);
    variances << 4.0, 9.0;
    const COJO::Matrix<Scalar> correlation = COJO::ldCorrelation(ldMatrix, variances, {0, 1});
    return check(close(correlation(0, 0), 1.0) && close(correlation(1, 1), 1.0) &&
                     close(correlation(0, 1), 0.25) && close(correlation(1, 0), 0.25),
                 "COJO LD correlation differs");
}

template <typename Scalar>
bool testPrecision() {
    COJO::Vector<Scalar> beta(2), betaSe(2), genotypeVarianceSampleSize(2), Nd(2), genotypeVariance(2), referenceGenotypeVariance(2);
    beta << 2.0, 4.0;
    betaSe << 0.5, 0.6;
    genotypeVarianceSampleSize << 9.0, 16.0;
    Nd << 100.0, 120.0;
    genotypeVariance << 2.0, 3.0;
    referenceGenotypeVariance << 1.0, 1.2;
    COJO::Sparse<Scalar> sampleSizeWeightedLd, inverseSampleSizeWeightedLd, inverseLd, sampleSizeWeightedReferenceLd, referenceLd;
    int initializeBCount = 0;
    int initializeZCount = 0;
    const COJO::Initialize initializeB = [&](const std::vector<int>&) {
        initializeBCount++;
        sampleSizeWeightedLd = identity<Scalar>(1);
        inverseSampleSizeWeightedLd = identity<Scalar>(1);
        inverseLd = identity<Scalar>(1);
        return true;
    };
    const COJO::Initialize initializeZ = [&](const std::vector<int>&) {
        initializeZCount++;
        sampleSizeWeightedReferenceLd = zMatrix<Scalar>(true);
        referenceLd = zMatrix<Scalar>(false);
        return true;
    };
    double variance = 0.0;
    const COJO::Input<Scalar> input{
        beta,
        betaSe,
        genotypeVarianceSampleSize,
        Nd,
        genotypeVariance,
        referenceGenotypeVariance,
        sampleSizeWeightedLd,
        inverseSampleSizeWeightedLd,
        inverseLd,
        sampleSizeWeightedReferenceLd,
        referenceLd,
        variance,
        100.0,
        0.9,
        0.0,
        true,
        initializeB,
        initializeZ,
    };

    COJO::Vector<Scalar> effects, standardErrors, pvalues;
    COJO::conditional(input, {0}, {1}, effects, standardErrors, pvalues);
    const double expectedVariance = (99.0 * 100.0 - 324.0) / 99.0;
    const double expectedConditionalSe = std::sqrt((1.0 / 360.0) *
                                                   (expectedVariance - (360.0 * 3.975 * 4.0) / 118.0));
    if (!check(initializeBCount == 1 && initializeZCount == 1, "COJO initialization callbacks differ") ||
        !check(close(variance, expectedVariance), "COJO residual variance differs") ||
        !check(effects.size() == 1 && close(effects[0], 3.975), "COJO conditional effect differs") ||
        !check(close(standardErrors[0], expectedConditionalSe), "COJO conditional SE differs") ||
        !check(pvalues[0] >= 0.0 && pvalues[0] <= 1.0, "COJO conditional p-value is invalid")) return false;

    const COJO::Vector<Scalar> jointEffects = COJO::Vector<Scalar>::Constant(1, 18.0);
    const COJO::Vector<Scalar> marginalEffects = COJO::Vector<Scalar>::Constant(1, 2.0);
    const double directVariance = COJO::residualVariance(input, {0}, jointEffects, marginalEffects);
    if (!check(close(directVariance, expectedVariance), "COJO direct residual variance differs")) return false;

    COJO::joint(input, {0}, effects, standardErrors, pvalues);
    return check(initializeBCount == 1 && initializeZCount == 1, "COJO repeated initialization differs") &&
           check(effects.size() == 1 && close(effects[0], 18.0), "COJO joint effect differs") &&
           check(close(standardErrors[0], std::sqrt(expectedVariance)), "COJO joint SE differs") &&
           check(pvalues[0] >= 0.0 && pvalues[0] <= 1.0, "COJO joint p-value is invalid");
}

template <typename Scalar>
bool testJointZeroBNiDiagonal() {
    COJO::Vector<Scalar> beta(1), betaSe(1), genotypeVarianceSampleSize(1), Nd(1), genotypeVariance(1), referenceGenotypeVariance(1);
    beta << Scalar(1.0);
    betaSe << Scalar(1.0);
    genotypeVarianceSampleSize << Scalar(1.0);
    Nd << Scalar(100.0);
    genotypeVariance << Scalar(1.0);
    referenceGenotypeVariance << Scalar(1.0);
    COJO::Sparse<Scalar> sampleSizeWeightedLd(1, 1);
    sampleSizeWeightedLd.insert(0, 0) = Scalar(1.0);
    sampleSizeWeightedLd.finalize();
    // A zero inverseSampleSizeWeightedLd diagonal drives the joint standard error below the guard
    // threshold, so the effect and SE are reset to zero and the p-value stays
    // at the exact one from its initialization instead of becoming NaN.
    const COJO::Sparse<Scalar> inverseSampleSizeWeightedLd(1, 1);
    const COJO::Sparse<Scalar> inverseLd = identity<Scalar>(1);
    const COJO::Sparse<Scalar> referenceLd = zMatrix<Scalar>(false);
    const COJO::Sparse<Scalar> sampleSizeWeightedReferenceLd = zMatrix<Scalar>(true);
    int initializeBCount = 0;
    int initializeZCount = 0;
    const COJO::Initialize initializeB = [&](const std::vector<int>&) {
        initializeBCount++;
        return true;
    };
    const COJO::Initialize initializeZ = [&](const std::vector<int>&) {
        initializeZCount++;
        return true;
    };
    double variance = 1.0;
    const COJO::Input<Scalar> input{
        beta,
        betaSe,
        genotypeVarianceSampleSize,
        Nd,
        genotypeVariance,
        referenceGenotypeVariance,
        sampleSizeWeightedLd,
        inverseSampleSizeWeightedLd,
        inverseLd,
        sampleSizeWeightedReferenceLd,
        referenceLd,
        variance,
        100.0,
        0.9,
        0.0,
        false,
        initializeB,
        initializeZ,
    };

    COJO::Vector<Scalar> effects, standardErrors, pvalues;
    COJO::joint(input, {0}, effects, standardErrors, pvalues);
    return check(initializeBCount == 0 && initializeZCount == 0,
                 "COJO zero B_N inverse diagonal initialized B or Z") &&
           check(variance == 1.0, "COJO zero B_N inverse diagonal changed residual variance") &&
           check(effects.size() == 1 && effects[0] == Scalar(0.0),
                 "COJO zero B_N inverse diagonal effect differs") &&
           check(standardErrors.size() == 1 && standardErrors[0] == Scalar(0.0),
                 "COJO zero B_N inverse diagonal SE differs") &&
           check(pvalues.size() == 1 && pvalues[0] == Scalar(1.0),
                 "COJO zero B_N inverse diagonal p-value differs");
}

template <typename Scalar>
bool testSelectEntry() {
    const double cutoff = 0.05;
    {
        std::vector<int> selected{9, 2, 7};
        std::vector<int> remaining{12, 4, 8};
        COJO::Vector<Scalar> effects, standardErrors, pvalues;
        std::vector<int> events;
        std::vector<std::vector<int>> conditionalSelected, conditionalRemaining, insertSelected;
        const COJO::EntryConditional<Scalar> conditionalCallback =
            [&](const std::vector<int>& indices, const std::vector<int>& candidates,
                COJO::Vector<Scalar>& callbackEffects, COJO::Vector<Scalar>& se, COJO::Vector<Scalar>& callbackPvalues) {
                events.push_back(1000);
                conditionalSelected.push_back(indices);
                conditionalRemaining.push_back(candidates);
                callbackEffects.resize(3);
                se.resize(3);
                callbackPvalues.resize(3);
                callbackEffects << Scalar(1.0), Scalar(2.0), Scalar(3.0);
                se << Scalar(4.0), Scalar(5.0), Scalar(6.0);
                callbackPvalues << Scalar(0.2), Scalar(0.001), Scalar(0.01);
            };
        const COJO::EntryInsert<Scalar> insertCallback =
            [&](const std::vector<int>& indices, int insertIndex) {
                events.push_back(insertIndex);
                insertSelected.push_back(indices);
                return true;
            };
        COJO::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standardErrors,
            pvalues,
            conditionalCallback,
            insertCallback,
        };
        if (!check(COJO::selectEntry(state, cutoff), "COJO entry immediate insertion failed")) return false;
        if (!check(events == std::vector<int>{1000, 4}, "COJO entry immediate callback order differs") ||
            !check(conditionalSelected == std::vector<std::vector<int>>{{9, 2, 7}},
                   "COJO entry conditional saw wrong selected indices") ||
            !check(conditionalRemaining == std::vector<std::vector<int>>{{12, 4, 8}},
                   "COJO entry conditional saw wrong remaining indices") ||
            !check(insertSelected == std::vector<std::vector<int>>{{9, 2, 7}},
                   "COJO entry insert saw mutated selected indices")) return false;
        if (!check(selected == std::vector<int>{2, 4, 7, 9}, "COJO entry selection is not sorted") ||
            !check(remaining == std::vector<int>{12, 8}, "COJO entry remaining erasure differs")) return false;
        if (!check(effects.size() == 3 && effects[0] == Scalar(1.0) && effects[1] == Scalar(2.0) &&
                       effects[2] == Scalar(3.0),
                   "COJO entry immediate effects differ") ||
            !check(standardErrors.size() == 3 && standardErrors[0] == Scalar(4.0) &&
                       standardErrors[1] == Scalar(5.0) && standardErrors[2] == Scalar(6.0),
                   "COJO entry immediate SE differ") ||
            !check(pvalues.size() == 3 && pvalues[0] == Scalar(0.2) && pvalues[1] == Scalar(0.001) &&
                       pvalues[2] == Scalar(0.01),
                   "COJO entry immediate p-values differ")) return false;
    }

    {
        std::vector<int> selected{5};
        std::vector<int> remaining{11, 3, 7};
        COJO::Vector<Scalar> effects, standardErrors, pvalues;
        std::vector<int> inserted;
        int conditionalCalls = 0;
        const COJO::EntryConditional<Scalar> conditionalCallback =
            [&](const std::vector<int>&, const std::vector<int>&, COJO::Vector<Scalar>& callbackEffects,
                COJO::Vector<Scalar>& se, COJO::Vector<Scalar>& callbackPvalues) {
                conditionalCalls++;
                callbackEffects = COJO::Vector<Scalar>::Constant(3, Scalar(7.0));
                se = COJO::Vector<Scalar>::Constant(3, Scalar(8.0));
                callbackPvalues.resize(3);
                callbackPvalues << Scalar(0.01), Scalar(0.001), Scalar(0.001);
            };
        const COJO::EntryInsert<Scalar> insertCallback =
            [&](const std::vector<int>& indices, int insertIndex) {
                if (!check(indices == std::vector<int>{5}, "COJO entry tie insert saw wrong selection")) return false;
                inserted.push_back(insertIndex);
                return true;
            };
        COJO::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standardErrors,
            pvalues,
            conditionalCallback,
            insertCallback,
        };
        if (!check(COJO::selectEntry(state, cutoff), "COJO entry tie insertion failed")) return false;
        if (!check(conditionalCalls == 1 && inserted == std::vector<int>{3},
                   "COJO entry tie did not choose the first minimum") ||
            !check(selected == std::vector<int>{3, 5}, "COJO entry tie selection differs") ||
            !check(remaining == std::vector<int>{11, 7}, "COJO entry tie remaining differs")) return false;
        if (!check(effects.size() == 3 && effects[0] == Scalar(7.0) && effects[2] == Scalar(7.0),
                   "COJO entry tie effects differ") ||
            !check(standardErrors.size() == 3 && standardErrors[0] == Scalar(8.0) &&
                       standardErrors[2] == Scalar(8.0),
                   "COJO entry tie SE differ") ||
            !check(pvalues.size() == 3 && pvalues[0] == Scalar(0.01) && pvalues[1] == Scalar(0.001) &&
                       pvalues[2] == Scalar(0.001),
                   "COJO entry tie p-values differ")) return false;
    }

    {
        std::vector<int> selected{2, 6};
        std::vector<int> remaining{1, 3, 5};
        COJO::Vector<Scalar> effects = COJO::Vector<Scalar>::Constant(1, Scalar(40.0));
        COJO::Vector<Scalar> standardErrors = COJO::Vector<Scalar>::Constant(1, Scalar(41.0));
        COJO::Vector<Scalar> pvalues = COJO::Vector<Scalar>::Constant(1, Scalar(42.0));
        int conditionalCalls = 0, insertCalls = 0;
        const COJO::EntryConditional<Scalar> conditionalCallback =
            [&](const std::vector<int>&, const std::vector<int>&, COJO::Vector<Scalar>& callbackEffects,
                COJO::Vector<Scalar>& se, COJO::Vector<Scalar>& callbackPvalues) {
                conditionalCalls++;
                callbackEffects.resize(3);
                se.resize(3);
                callbackPvalues.resize(3);
                callbackEffects << Scalar(10.0), Scalar(11.0), Scalar(12.0);
                se << Scalar(13.0), Scalar(14.0), Scalar(15.0);
                callbackPvalues << Scalar(0.4), Scalar(0.25), Scalar(0.8);
            };
        const COJO::EntryInsert<Scalar> insertCallback =
            [&](const std::vector<int>&, int) {
                insertCalls++;
                return true;
            };
        COJO::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standardErrors,
            pvalues,
            conditionalCallback,
            insertCallback,
        };
        if (!check(!COJO::selectEntry(state, 0.25), "COJO entry accepted p-value equal to cutoff")) return false;
        if (!check(conditionalCalls == 1 && insertCalls == 0, "COJO entry cutoff rejection made wrong calls") ||
            !check(selected == std::vector<int>{2, 6}, "COJO entry cutoff rejection changed selection") ||
            !check(remaining == std::vector<int>{1, 3, 5}, "COJO entry cutoff rejection changed remaining")) return false;
        if (!check(effects.size() == 3 && effects[0] == Scalar(10.0) && effects[1] == Scalar(11.0) &&
                       effects[2] == Scalar(12.0),
                   "COJO entry cutoff rejection effects differ") ||
            !check(standardErrors.size() == 3 && standardErrors[0] == Scalar(13.0) &&
                       standardErrors[1] == Scalar(14.0) && standardErrors[2] == Scalar(15.0),
                   "COJO entry cutoff rejection SE differ") ||
            !check(pvalues.size() == 3 && pvalues[0] == Scalar(0.4) && pvalues[1] == Scalar(0.25) &&
                       pvalues[2] == Scalar(0.8),
                   "COJO entry cutoff rejection p-values differ")) return false;
    }

    {
        std::vector<int> selected{6, 1};
        std::vector<int> remaining{10, 2, 8, 4};
        COJO::Vector<Scalar> effects, standardErrors, pvalues;
        std::vector<int> events;
        std::vector<std::vector<int>> insertSelected, insertRemaining;
        const COJO::EntryConditional<Scalar> conditionalCallback =
            [&](const std::vector<int>&, const std::vector<int>&, COJO::Vector<Scalar>& callbackEffects,
                COJO::Vector<Scalar>& se, COJO::Vector<Scalar>& callbackPvalues) {
                events.push_back(1000);
                callbackEffects.resize(4);
                se.resize(4);
                callbackPvalues.resize(4);
                callbackEffects << Scalar(20.0), Scalar(21.0), Scalar(22.0), Scalar(23.0);
                se << Scalar(24.0), Scalar(25.0), Scalar(26.0), Scalar(27.0);
                callbackPvalues << Scalar(0.4), Scalar(0.02), Scalar(0.001), Scalar(0.003);
            };
        const COJO::EntryInsert<Scalar> insertCallback =
            [&](const std::vector<int>& indices, int insertIndex) {
                events.push_back(insertIndex);
                insertSelected.push_back(indices);
                insertRemaining.push_back(remaining);
                return insertIndex == 2;
            };
        COJO::EntryState<Scalar> state{
            selected,
            remaining,
            effects,
            standardErrors,
            pvalues,
            conditionalCallback,
            insertCallback,
        };
        if (!check(COJO::selectEntry(state, cutoff), "COJO entry insertion retry failed")) return false;
        if (!check(events == std::vector<int>{1000, 8, 4, 2}, "COJO entry retry callback order differs") ||
            !check(insertSelected == std::vector<std::vector<int>>{{6, 1}, {6, 1}, {6, 1}},
                   "COJO entry retry insert saw mutated selected indices") ||
            !check(insertRemaining == std::vector<std::vector<int>>{
                                          {10, 2, 8, 4}, {10, 2, 4}, {10, 2}},
                   "COJO entry retry insert saw wrong remaining indices")) return false;
        if (!check(selected == std::vector<int>{1, 2, 6}, "COJO entry retry selection differs") ||
            !check(remaining == std::vector<int>{10}, "COJO entry retry remaining erasure differs")) return false;
        return check(effects.size() == 4 && effects[0] == Scalar(20.0) && effects[1] == Scalar(21.0) &&
                         effects[2] == Scalar(22.0) && effects[3] == Scalar(23.0),
                     "COJO entry retry effects differ") &&
               check(standardErrors.size() == 4 && standardErrors[0] == Scalar(24.0) &&
                         standardErrors[1] == Scalar(25.0) && standardErrors[2] == Scalar(26.0) &&
                         standardErrors[3] == Scalar(27.0),
                     "COJO entry retry SE differ") &&
               check(pvalues.size() == 4 && pvalues[0] == Scalar(0.4) && pvalues[1] == Scalar(0.02) &&
                         pvalues[2] == Scalar(0.001) && pvalues[3] == Scalar(0.003),
                     "COJO entry retry p-values differ");
    }
}

template <typename Scalar>
bool testSelectBackward() {
    const double cutoff = 0.05;
    {
        std::vector<int> selected{3, 7, 11, 15};
        COJO::Vector<Scalar> effects, standardErrors, pvalues;
        int removals = 0;
        std::vector<int> events, erased;
        std::vector<std::vector<int>> jointSelected, eraseSelected;
        const std::vector<std::vector<double>> sequence{
            {0.2, 0.001, 0.4, 0.01},
            {0.5, 0.01, 0.2},
            {0.3, 0.2},
            {0.4},
        };
        const COJO::BackwardJoint<Scalar> jointCallback =
            [&](const std::vector<int>& indices, COJO::Vector<Scalar>& callbackEffects,
                COJO::Vector<Scalar>& se, COJO::Vector<Scalar>& callbackPvalues) {
                const auto call = static_cast<int>(jointSelected.size());
                jointSelected.push_back(indices);
                events.push_back(1000 + call);
                callbackEffects.resize(indices.size());
                se.resize(indices.size());
                callbackPvalues.resize(indices.size());
                const int numIndices = static_cast<int>(indices.size());
                for (int i = 0; i < numIndices; i++) {
                    callbackEffects[i] = Scalar(call * 10 + i);
                    se[i] = Scalar(call * 100 + i);
                    callbackPvalues[i] = Scalar(sequence[call][i]);
                }
            };
        const COJO::BackwardErase<Scalar> eraseCallback =
            [&](const std::vector<int>& indices, int eraseIndex) {
                eraseSelected.push_back(indices);
                erased.push_back(eraseIndex);
                events.push_back(eraseIndex);
            };
        COJO::BackwardState<Scalar> state{
            selected,
            effects,
            standardErrors,
            pvalues,
            removals,
            jointCallback,
            eraseCallback,
        };
        COJO::selectBackward(state, cutoff);
        if (!check(events == std::vector<int>{1000, 11, 1001, 3, 1002, 7, 1003, 15},
                   "COJO backward callback order differs")) return false;
        if (!check(erased == std::vector<int>{11, 3, 7, 15}, "COJO backward erased IDs differ")) return false;
        if (!check(eraseSelected == std::vector<std::vector<int>>{
                                        {3, 7, 11, 15}, {3, 7, 15}, {7, 15}, {15}},
                   "COJO backward erase saw wrong selected indices")) return false;
        if (!check(jointSelected == std::vector<std::vector<int>>{
                                        {3, 7, 11, 15}, {3, 7, 15}, {7, 15}, {15}},
                   "COJO backward joint saw wrong selected indices")) return false;
        if (!check(removals == 4, "COJO backward removal counter differs")) return false;
        if (!check(selected.empty(), "COJO backward final selection is not empty")) return false;
        if (!check(effects.size() == 1 && effects[0] == Scalar(30.0),
                   "COJO backward final effect differs") ||
            !check(standardErrors.size() == 1 && standardErrors[0] == Scalar(300.0),
                   "COJO backward final SE differs") ||
            !check(pvalues.size() == 1 && pvalues[0] == Scalar(0.4),
                   "COJO backward final p-value differs")) return false;
    }

    {
        std::vector<int> selected{5, 9, 13};
        COJO::Vector<Scalar> effects, standardErrors, pvalues;
        int removals = 0;
        std::vector<int> erased;
        std::vector<std::vector<int>> eraseSelected;
        const std::vector<std::vector<double>> sequence{{0.9, 0.9, 0.1}, {0.02, 0.03}};
        int jointCalls = 0;
        const COJO::BackwardJoint<Scalar> jointCallback =
            [&](const std::vector<int>& indices, COJO::Vector<Scalar>& callbackEffects,
                COJO::Vector<Scalar>& se, COJO::Vector<Scalar>& callbackPvalues) {
                const int call = jointCalls++;
                callbackEffects.resize(indices.size());
                se.resize(indices.size());
                callbackPvalues.resize(indices.size());
                const int numIndices = static_cast<int>(indices.size());
                for (int i = 0; i < numIndices; i++) {
                    callbackEffects[i] = Scalar(call * 10 + i);
                    se[i] = Scalar(call * 100 + i);
                    callbackPvalues[i] = Scalar(sequence[call][i]);
                }
            };
        const COJO::BackwardErase<Scalar> eraseCallback =
            [&](const std::vector<int>& indices, int eraseIndex) {
                eraseSelected.push_back(indices);
                erased.push_back(eraseIndex);
            };
        COJO::BackwardState<Scalar> state{
            selected,
            effects,
            standardErrors,
            pvalues,
            removals,
            jointCallback,
            eraseCallback,
        };
        COJO::selectBackward(state, cutoff);
        if (!check(erased == std::vector<int>{5}, "COJO backward tie erased the wrong ID") ||
            !check(eraseSelected == std::vector<std::vector<int>>{{5, 9, 13}},
                   "COJO backward tie erase saw wrong selected indices")) return false;
        if (!check(removals == 1, "COJO backward tie removal counter differs")) return false;
        if (!check(selected == std::vector<int>{9, 13}, "COJO backward tie final selection differs")) return false;
        if (!check(effects.size() == 2 && effects[0] == Scalar(10.0) && effects[1] == Scalar(11.0),
                   "COJO backward tie final effect differs") ||
            !check(standardErrors.size() == 2 && standardErrors[0] == Scalar(100.0) &&
                       standardErrors[1] == Scalar(101.0),
                   "COJO backward tie final SE differs") ||
            !check(pvalues.size() == 2 && pvalues[0] == Scalar(0.02) && pvalues[1] == Scalar(0.03),
                   "COJO backward tie final p-value differs")) return false;
    }

    {
        std::vector<int> selected{2, 4};
        COJO::Vector<Scalar> effects, standardErrors, pvalues;
        int removals = 0;
        int jointCalls = 0, eraseCalls = 0;
        const double exactCutoff = 0.25;
        const COJO::BackwardJoint<Scalar> jointCallback =
            [&](const std::vector<int>& indices, COJO::Vector<Scalar>& callbackEffects,
                COJO::Vector<Scalar>& se, COJO::Vector<Scalar>& callbackPvalues) {
                jointCalls++;
                callbackEffects.resize(indices.size());
                se.resize(indices.size());
                callbackPvalues.resize(indices.size());
                const int numIndices = static_cast<int>(indices.size());
                for (int i = 0; i < numIndices; i++) {
                    callbackEffects[i] = Scalar(i + 1);
                    se[i] = Scalar(i + 2);
                    callbackPvalues[i] = Scalar(exactCutoff);
                }
            };
        const COJO::BackwardErase<Scalar> eraseCallback =
            [&](const std::vector<int>&, int) { eraseCalls++; };
        COJO::BackwardState<Scalar> state{
            selected,
            effects,
            standardErrors,
            pvalues,
            removals,
            jointCallback,
            eraseCallback,
        };
        COJO::selectBackward(state, exactCutoff);
        if (!check(jointCalls == 1 && eraseCalls == 0, "COJO backward cutoff equality made calls") ||
            !check(removals == 0, "COJO backward cutoff equality removed SNPs") ||
            !check(selected == std::vector<int>{2, 4}, "COJO backward cutoff equality changed selection")) return false;
        if (!check(effects.size() == 2 && effects[0] == Scalar(1.0) && effects[1] == Scalar(2.0),
                   "COJO backward cutoff equality effect differs") ||
            !check(standardErrors.size() == 2 && standardErrors[0] == Scalar(2.0) &&
                       standardErrors[1] == Scalar(3.0),
                   "COJO backward cutoff equality SE differs") ||
            !check(pvalues.size() == 2 && pvalues[0] == Scalar(exactCutoff) && pvalues[1] == Scalar(exactCutoff),
                   "COJO backward cutoff equality p-value differs")) return false;
    }

    {
        std::vector<int> selected;
        COJO::Vector<Scalar> effects = COJO::Vector<Scalar>::Constant(2, Scalar(42.0));
        COJO::Vector<Scalar> standardErrors = COJO::Vector<Scalar>::Constant(2, Scalar(43.0));
        COJO::Vector<Scalar> pvalues = COJO::Vector<Scalar>::Constant(2, Scalar(44.0));
        int removals = 7;
        int jointCalls = 0, eraseCalls = 0;
        const COJO::BackwardJoint<Scalar> jointCallback =
            [&](const std::vector<int>&, COJO::Vector<Scalar>&, COJO::Vector<Scalar>&,
                COJO::Vector<Scalar>&) { jointCalls++; };
        const COJO::BackwardErase<Scalar> eraseCallback =
            [&](const std::vector<int>&, int) { eraseCalls++; };
        COJO::BackwardState<Scalar> state{
            selected,
            effects,
            standardErrors,
            pvalues,
            removals,
            jointCallback,
            eraseCallback,
        };
        COJO::selectBackward(state, cutoff);
        return check(jointCalls == 0 && eraseCalls == 0, "COJO backward empty selection made calls") &&
               check(removals == 7, "COJO backward empty selection changed the counter") &&
               check(effects.size() == 2 && effects[0] == Scalar(42.0) && effects[1] == Scalar(42.0),
                     "COJO backward empty selection changed effects") &&
               check(standardErrors.size() == 2 && standardErrors[0] == Scalar(43.0) &&
                         standardErrors[1] == Scalar(43.0),
                     "COJO backward empty selection changed SE") &&
               check(pvalues.size() == 2 && pvalues[0] == Scalar(44.0) && pvalues[1] == Scalar(44.0),
                     "COJO backward empty selection changed p-values");
    }
}

template <typename Scalar>
struct StepwiseFixture {
    std::vector<int> selected, remaining;
    COJO::Vector<Scalar> effects, standardErrors, pvalues;
    COJO::Vector<Scalar> marginalChisq, marginalPvalues;
    int includeCount;
    double cutoff;
    int algorithm;
    uint64_t topSNPs;
    std::vector<int> events;
    std::vector<std::vector<int>> entrySelected, entryRemaining, backwardSelected;
    bool aliases = true;
    std::function<bool(std::vector<int>&, std::vector<int>&)> entryAction;
    std::function<void(std::vector<int>&)> backwardAction;
    COJO::StepwiseEntry<Scalar> entryCallback;
    COJO::StepwiseBackward<Scalar> backwardCallback;

    StepwiseFixture(const std::vector<int>& initialSelected, const COJO::Vector<Scalar>& chisq,
                    const COJO::Vector<Scalar>& pvalue, int count, double pCutoff,
                    int selectionAlgorithm, uint64_t top) : selected(initialSelected), effects(COJO::Vector<Scalar>::Constant(2, Scalar(-1.0))),
                                                            standardErrors(COJO::Vector<Scalar>::Constant(2, Scalar(-2.0))),
                                                            pvalues(COJO::Vector<Scalar>::Constant(2, Scalar(-3.0))),
                                                            marginalChisq(chisq), marginalPvalues(pvalue), includeCount(count), cutoff(pCutoff),
                                                            algorithm(selectionAlgorithm), topSNPs(top) {
        entryCallback = [this](std::vector<int>& indices, std::vector<int>& candidates,
                               COJO::Vector<Scalar>& callbackEffects, COJO::Vector<Scalar>& se,
                               COJO::Vector<Scalar>& callbackPvalues) {
            const auto call = static_cast<int>(entrySelected.size());
            events.push_back(1);
            entrySelected.push_back(indices);
            entryRemaining.push_back(candidates);
            aliases = aliases && &indices == &selected && &candidates == &remaining &&
                      &callbackEffects == &effects && &se == &standardErrors && &callbackPvalues == &pvalues;
            callbackEffects = COJO::Vector<Scalar>::Constant(1, Scalar(10 + call));
            standardErrors = COJO::Vector<Scalar>::Constant(1, Scalar(20 + call));
            callbackPvalues = COJO::Vector<Scalar>::Constant(1, Scalar(30 + call));
            if (entryAction) return entryAction(indices, candidates);
            return false;
        };
        backwardCallback = [this](std::vector<int>& indices, COJO::Vector<Scalar>& callbackEffects,
                                  COJO::Vector<Scalar>& se, COJO::Vector<Scalar>& callbackPvalues) {
            const auto call = static_cast<int>(backwardSelected.size());
            events.push_back(2);
            backwardSelected.push_back(indices);
            aliases = aliases && &indices == &selected && &callbackEffects == &effects &&
                      &se == &standardErrors && &callbackPvalues == &pvalues;
            callbackEffects = COJO::Vector<Scalar>::Constant(1, Scalar(100 + call));
            standardErrors = COJO::Vector<Scalar>::Constant(1, Scalar(200 + call));
            callbackPvalues = COJO::Vector<Scalar>::Constant(1, Scalar(300 + call));
            if (backwardAction) backwardAction(indices);
        };
    }

    COJO::StepwiseState<Scalar> state() {
        return {selected, remaining, effects, standardErrors, pvalues, marginalChisq,
                marginalPvalues, includeCount, cutoff, algorithm, topSNPs, entryCallback,
                backwardCallback};
    }
};

template <typename Scalar>
bool testSelectStepwise() {
    {
        COJO::Vector<Scalar> chisq(8), pvalues(8);
        chisq << 8.0, 8.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0;
        pvalues << 0.05, 0.01, 0.01, 0.5, 0.5, 0.5, 0.5, 0.5;
        StepwiseFixture<Scalar> fixture({8}, chisq, pvalues, 3, 0.05, 1, 100);
        fixture.remaining.push_back(7);
        const COJO::StepwiseState<Scalar> state = fixture.state();
        COJO::selectStepwise(state);
        if (!check(fixture.events.empty(), "COJO stepwise initial rejection made callbacks") ||
            !check(fixture.selected == std::vector<int>{8},
                   "COJO stepwise initial rejection changed selection") ||
            !check(fixture.remaining == std::vector<int>{7, 0, 1, 2},
                   "COJO stepwise initial rejection did not append remaining indices") ||
            !check(fixture.aliases && state.algorithm == 1,
                   "COJO stepwise initial rejection changed aliases or algorithm")) return false;
        if (!check(fixture.effects.size() == 2 && fixture.effects[0] == Scalar(-1.0) &&
                       fixture.effects[1] == Scalar(-1.0),
                   "COJO stepwise initial rejection changed effects") ||
            !check(fixture.standardErrors.size() == 2 && fixture.standardErrors[0] == Scalar(-2.0) &&
                       fixture.standardErrors[1] == Scalar(-2.0),
                   "COJO stepwise initial rejection changed SE") ||
            !check(fixture.pvalues.size() == 2 && fixture.pvalues[0] == Scalar(-3.0) &&
                       fixture.pvalues[1] == Scalar(-3.0),
                   "COJO stepwise initial rejection changed p-values")) return false;
    }

    {
        COJO::Vector<Scalar> chisq(3), pvalues(3);
        chisq << 9.0, 8.0, 7.0;
        pvalues << 0.001, 0.001, 0.001;
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 3, 0.05, 0, 100);
        fixture.entryAction = [](std::vector<int>& selected, std::vector<int>& remaining) {
            if (selected != std::vector<int>{0}) return false;
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        const COJO::StepwiseState<Scalar> state = fixture.state();
        COJO::selectStepwise(state);
        if (!check(fixture.events == std::vector<int>{1, 1, 2},
                   "COJO stepwise forward switch callback order differs") ||
            !check(fixture.entrySelected == std::vector<std::vector<int>>{{0}, {0, 1}} &&
                       fixture.entryRemaining == std::vector<std::vector<int>>{{1, 2}, {2}},
                   "COJO stepwise forward switch entry inputs differ") ||
            !check(fixture.backwardSelected == std::vector<std::vector<int>>{{0, 1}},
                   "COJO stepwise forward switch did not make one final backward call") ||
            !check(state.algorithm == 0 && fixture.algorithm == 0,
                   "COJO stepwise forward switch wrote back the algorithm") ||
            !check(fixture.aliases, "COJO stepwise forward switch changed output aliases")) return false;
        if (!check(fixture.selected == std::vector<int>{0, 1} &&
                       fixture.remaining == std::vector<int>{2},
                   "COJO stepwise forward switch selection differs") ||
            !check(fixture.effects.size() == 1 && fixture.effects[0] == Scalar(100.0) &&
                       fixture.standardErrors[0] == Scalar(200.0) && fixture.pvalues[0] == Scalar(300.0),
                   "COJO stepwise forward switch outputs differ")) return false;
    }

    {
        COJO::Vector<Scalar> chisq(4), pvalues(4);
        chisq << 9.0, 8.0, 7.0, 6.0;
        pvalues = COJO::Vector<Scalar>::Constant(4, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 4, 0.001, 0, 100);
        fixture.entryAction = [](std::vector<int>& selected, std::vector<int>& remaining) {
            if (selected.size() >= 3) return false;
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        const COJO::StepwiseState<Scalar> state = fixture.state();
        COJO::selectStepwise(state);
        if (!check(fixture.events == std::vector<int>{1, 2, 1, 2, 1},
                   "COJO true stepwise callback order differs") ||
            !check(fixture.entrySelected == std::vector<std::vector<int>>{{0}, {0, 1}, {0, 1, 2}} &&
                       fixture.entryRemaining == std::vector<std::vector<int>>{{1, 2, 3}, {2, 3}, {3}},
                   "COJO true stepwise entry inputs differ") ||
            !check(fixture.backwardSelected == std::vector<std::vector<int>>{{0, 1}, {0, 1, 2}},
                   "COJO true stepwise inner backward calls differ") ||
            !check(state.algorithm == 0 && fixture.aliases,
                   "COJO true stepwise changed algorithm or aliases")) return false;
        if (!check(fixture.selected == std::vector<int>{0, 1, 2} &&
                       fixture.remaining == std::vector<int>{3},
                   "COJO true stepwise selection differs") ||
            !check(fixture.effects.size() == 1 && fixture.effects[0] == Scalar(12.0) &&
                       fixture.standardErrors[0] == Scalar(22.0) && fixture.pvalues[0] == Scalar(32.0),
                   "COJO true stepwise outputs differ")) return false;
    }

    {
        COJO::Vector<Scalar> chisq(3), pvalues(3);
        chisq << 9.0, 8.0, 7.0;
        pvalues = COJO::Vector<Scalar>::Constant(3, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 3, 0.001, 1, 100);
        const COJO::StepwiseState<Scalar> state = fixture.state();
        COJO::selectStepwise(state);
        if (!check(fixture.events == std::vector<int>{1},
                   "COJO stepwise entry rejection did not break immediately") ||
            !check(fixture.entrySelected == std::vector<std::vector<int>>{{0}} &&
                       fixture.entryRemaining == std::vector<std::vector<int>>{{1, 2}} &&
                       fixture.backwardSelected.empty(),
                   "COJO stepwise entry rejection callback inputs differ") ||
            !check(fixture.selected == std::vector<int>{0} &&
                       fixture.remaining == std::vector<int>{1, 2},
                   "COJO stepwise entry rejection changed selection") ||
            !check(fixture.aliases, "COJO stepwise entry rejection changed aliases")) return false;
        if (!check(fixture.effects.size() == 1 && fixture.effects[0] == Scalar(10.0) &&
                       fixture.standardErrors[0] == Scalar(20.0) && fixture.pvalues[0] == Scalar(30.0),
                   "COJO stepwise entry rejection outputs differ")) return false;
    }

    {
        COJO::Vector<Scalar> chisq(4), pvalues(4);
        chisq << 9.0, 8.0, 6.0, 7.0;
        pvalues = COJO::Vector<Scalar>::Constant(4, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 4, 0.001, 0, 100);
        fixture.entryAction = [](std::vector<int>& selected, std::vector<int>& remaining) {
            if (selected != std::vector<int>{0}) return false;
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        fixture.backwardAction = [](std::vector<int>& selected) { selected.clear(); };
        const COJO::StepwiseState<Scalar> state = fixture.state();
        COJO::selectStepwise(state);
        if (!check(fixture.events == std::vector<int>{1, 2, 1},
                   "COJO stepwise reselection callback order differs") ||
            !check(fixture.entrySelected == std::vector<std::vector<int>>{{0}, {3}} &&
                       fixture.entryRemaining == std::vector<std::vector<int>>{{1, 2, 3}, {2}},
                   "COJO stepwise reselection did not choose the largest remaining chisq") ||
            !check(fixture.backwardSelected == std::vector<std::vector<int>>{{0, 1}},
                   "COJO stepwise reselection made an unexpected backward call") ||
            !check(fixture.selected == std::vector<int>{3} &&
                       fixture.remaining == std::vector<int>{2},
                   "COJO stepwise reselection final indices differ") ||
            !check(fixture.aliases, "COJO stepwise reselection changed aliases")) return false;
        if (!check(fixture.effects.size() == 1 && fixture.effects[0] == Scalar(11.0) &&
                       fixture.standardErrors[0] == Scalar(21.0) && fixture.pvalues[0] == Scalar(31.0),
                   "COJO stepwise reselection outputs differ")) return false;
    }

    {
        COJO::Vector<Scalar> chisq(3), pvalues(3);
        chisq << 9.0, 8.0, 7.0;
        pvalues = COJO::Vector<Scalar>::Constant(3, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 3, 0.001, 0, 100);
        fixture.entryAction = [](std::vector<int>& selected, std::vector<int>& remaining) {
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        fixture.backwardAction = [](std::vector<int>& selected) {
            if (selected == std::vector<int>{0, 1}) selected.clear();
        };
        const COJO::StepwiseState<Scalar> state = fixture.state();
        COJO::selectStepwise(state);
        if (!check(fixture.events == std::vector<int>{1, 2, 2},
                   "COJO stepwise remain-only post-loop callback order differs") ||
            !check(fixture.entrySelected == std::vector<std::vector<int>>{{0}} &&
                       fixture.entryRemaining == std::vector<std::vector<int>>{{1, 2}},
                   "COJO stepwise remain-only reselection called entry") ||
            !check(fixture.backwardSelected == std::vector<std::vector<int>>{{0, 1}, {2}},
                   "COJO stepwise remain-only post-loop backward inputs differ") ||
            !check(fixture.selected == std::vector<int>{2} && fixture.remaining.empty(),
                   "COJO stepwise remain-only final indices differ") ||
            !check(fixture.aliases, "COJO stepwise remain-only path changed aliases")) return false;
        if (!check(fixture.effects.size() == 1 && fixture.effects[0] == Scalar(101.0) &&
                       fixture.standardErrors[0] == Scalar(201.0) && fixture.pvalues[0] == Scalar(301.0),
                   "COJO stepwise remain-only outputs differ")) return false;
    }

    {
        // The fourth entry grows the selection from four to five SNPs, reaching the
        // periodic progress branch (5 % 5 == 0 with prev_num == 4).
        COJO::Vector<Scalar> chisq(6), pvalues(6);
        chisq << 9.0, 8.0, 7.0, 6.0, 5.0, 4.0;
        pvalues = COJO::Vector<Scalar>::Constant(6, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 6, 0.001, 1, 100);
        fixture.entryAction = [](std::vector<int>& selected, std::vector<int>& remaining) {
            if (selected.size() >= 5) return false;
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        const COJO::StepwiseState<Scalar> state = fixture.state();
        COJO::selectStepwise(state);
        if (!check(fixture.events == std::vector<int>{1, 1, 1, 1, 1},
                   "COJO stepwise five-SNP progress callback order differs") ||
            !check(fixture.entrySelected == std::vector<std::vector<int>>{
                                                {0}, {0, 1}, {0, 1, 2}, {0, 1, 2, 3}, {0, 1, 2, 3, 4}} &&
                       fixture.entryRemaining == std::vector<std::vector<int>>{{1, 2, 3, 4, 5}, {2, 3, 4, 5}, {3, 4, 5}, {4, 5}, {5}},
                   "COJO stepwise five-SNP progress entry inputs differ") ||
            !check(fixture.backwardSelected.empty(), "COJO stepwise five-SNP progress made a backward call") || !check(fixture.selected == std::vector<int>{0, 1, 2, 3, 4} && fixture.remaining == std::vector<int>{5}, "COJO stepwise five-SNP progress selection differs") || !check(state.algorithm == 1 && fixture.aliases, "COJO stepwise five-SNP progress changed algorithm or aliases")) return false;
        if (!check(fixture.effects.size() == 1 && fixture.effects[0] == Scalar(14.0) &&
                       fixture.standardErrors[0] == Scalar(24.0) && fixture.pvalues[0] == Scalar(34.0),
                   "COJO stepwise five-SNP progress outputs differ")) return false;
    }

    {
        COJO::Vector<Scalar> chisq(5), pvalues(5);
        chisq << 9.0, 8.0, 7.0, 6.0, 5.0;
        pvalues = COJO::Vector<Scalar>::Constant(5, Scalar(0.0001));
        StepwiseFixture<Scalar> fixture({}, chisq, pvalues, 5, 0.001, 1, 2);
        fixture.entryAction = [](std::vector<int>& selected, std::vector<int>& remaining) {
            selected.push_back(remaining.front());
            remaining.erase(remaining.begin());
            return true;
        };
        const COJO::StepwiseState<Scalar> state = fixture.state();
        COJO::selectStepwise(state);
        if (!check(fixture.events == std::vector<int>{1},
                   "COJO stepwise topSNPs termination callback order differs") ||
            !check(fixture.entrySelected == std::vector<std::vector<int>>{{0}} &&
                       fixture.entryRemaining == std::vector<std::vector<int>>{{1, 2, 3, 4}} &&
                       fixture.backwardSelected.empty(),
                   "COJO stepwise topSNPs termination inputs differ") ||
            !check(fixture.selected == std::vector<int>{0, 1} &&
                       fixture.remaining == std::vector<int>{2, 3, 4},
                   "COJO stepwise topSNPs termination indices differ") ||
            !check(fixture.aliases, "COJO stepwise topSNPs termination changed aliases")) return false;
        return check(fixture.effects.size() == 1 && fixture.effects[0] == Scalar(10.0) &&
                         fixture.standardErrors[0] == Scalar(20.0) && fixture.pvalues[0] == Scalar(30.0),
                     "COJO stepwise topSNPs termination outputs differ");
    }
}

} // namespace

int main() {
    return testPartitionGiven() && testWriteGiven() && testWriteConditional() && testWriteJoint() &&
                   testSummaryMoments<float>() && testSummaryMoments<double>() &&
                   testWriteLd<float>() && testWriteLd<double>() &&
                   testLD<float>() && testLD<double>() && testPrecision<float>() && testPrecision<double>() &&
                   testJointZeroBNiDiagonal<float>() && testJointZeroBNiDiagonal<double>() &&
                   testSelectEntry<float>() && testSelectEntry<double>() &&
                   testSelectBackward<float>() && testSelectBackward<double>() &&
                   testSelectStepwise<float>() && testSelectStepwise<double>() &&
                   testInitializeB<float>() && testInitializeB<double>() &&
                   testInitializeZ<float>() && testInitializeZ<double>() &&
                   testInsertBAndZ<float>() && testInsertBAndZ<double>() &&
                   testInsertBAndZCollinearFailure<float>() && testInsertBAndZCollinearFailure<double>() &&
                   testInsertBAndZEmptyZ<float>() && testInsertBAndZEmptyZ<double>() &&
                   testEraseBAndZ<float>() && testEraseBAndZ<double>() &&
                   testEraseBAndZEmptyZ<float>() && testEraseBAndZEmptyZ<double>() &&
                   testEraseBAndZToEmpty<float>() && testEraseBAndZToEmpty<double>()
               ? 0
               : 1;
}
