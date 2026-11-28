#include "analysis/PCAdjust.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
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

bool close(double actual, double expected, double tolerance = 1e-12) {
    return std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected));
}

bool testWriteAdjusted() {
    const std::vector<PCAdjust::AdjustedRecord> records{
        {"rsC", "A", "G", 0.25, -0.125, 0.05, 0.001, 1234, 0.5, -0.75},
        {"rsA", "C", "T", 0.4, 0.2, 0.1, 0.05, 2000, -0.3, 0.6}
    };
    std::ostringstream out;
    PCAdjust::writeAdjusted(out, records);
    const std::string expected =
        "SNP\tA1\tA2\tfreq\tb\tse\tp\tN\tbC\tbzx\n"
        "rsC\tA\tG\t0.25\t-0.125\t0.05\t0.001\t1234\t0.5\t-0.75\n"
        "rsA\tC\tT\t0.4\t0.2\t0.1\t0.05\t2000\t-0.3\t0.6\n";
    if(!check(out.str() == expected, "PC-adjust adjusted effect table differs")) return false;

    std::ostringstream empty;
    PCAdjust::writeAdjusted(empty, {});
    return check(empty.str() == "SNP\tA1\tA2\tfreq\tb\tse\tp\tN\tbC\tbzx\n",
                 "PC-adjust empty adjusted effect table header differs");
}

bool testUpdateSnpFreq() {
    const std::vector<std::string> metaNames{"rsA", "rsB", "rsC", "rsD", "rsE"};
    const std::vector<int> remain{2, 0, 4, 3, 1};
    const std::map<std::string, int> snpNameMap{{"rsC", 1}};
    const std::vector<double> referenceFreq{0.8, 0.3};
    const double nan = std::numeric_limits<double>::quiet_NaN();
    Eigen::MatrixXd metaFreq = Eigen::MatrixXd::Constant(5, 3, nan);
    std::vector<std::vector<bool>> snpFlags(3, std::vector<bool>(5, false));

    metaFreq(2, 0) = 0.8;
    metaFreq(2, 2) = 0.7;
    snpFlags[0][2] = snpFlags[1][2] = snpFlags[2][2] = true;

    metaFreq(0, 0) = 0.2;
    metaFreq(0, 2) = 0.9;
    snpFlags[0][0] = snpFlags[1][0] = true;

    metaFreq(4, 2) = 0.9;
    snpFlags[0][4] = snpFlags[1][4] = true;

    metaFreq(3, 1) = 0.35;
    snpFlags[0][3] = snpFlags[1][3] = snpFlags[2][3] = true;

    metaFreq(1, 2) = 0.6;
    snpFlags[0][1] = snpFlags[1][1] = true;

    const auto metaNamesCopy = metaNames;
    const auto remainCopy = remain;
    const auto snpNameMapCopy = snpNameMap;
    const auto referenceFreqCopy = referenceFreq;
    const auto snpFlagsCopy = snpFlags;

    const std::vector<std::string> missing = PCAdjust::updateSnpFreq(
        metaNames, remain, snpNameMap, referenceFreq, metaFreq, snpFlags, 3);

    if(!check(missing == std::vector<std::string>({"rsE", "rsB"}),
              "PC-adjust missing-frequency SNP order differs")) return false;
    for(int j = 0; j < 3; j++) {
        if(!check(close(metaFreq(2, j), 0.15), "PC-adjust reference frequency did not take priority")) return false;
    }
    if(!check(close(metaFreq(0, 0), 0.2) && close(metaFreq(0, 1), 0.2) && close(metaFreq(0, 2), 0.9),
              "PC-adjust summary fallback, NaN filling, or invalid-flag preservation differs") ||
       !check(close(metaFreq(3, 0), 0.0) && close(metaFreq(3, 1), 0.35) && close(metaFreq(3, 2), 0.35),
              "PC-adjust first available summary frequency or NaN filling differs") ||
       !check(close(metaFreq(4, 0), 0.0) && close(metaFreq(4, 1), 0.0) && close(metaFreq(4, 2), 0.9),
              "PC-adjust no-information frequency update or invalid-flag preservation differs") ||
       !check(close(metaFreq(1, 0), 0.0) && close(metaFreq(1, 1), 0.0) && close(metaFreq(1, 2), 0.6),
              "PC-adjust no-information SNP mutation differs")) return false;
    return check(metaNames == metaNamesCopy && remain == remainCopy && snpNameMap == snpNameMapCopy &&
                 referenceFreq == referenceFreqCopy && snpFlags == snpFlagsCopy,
                 "PC-adjust frequency update modified an input other than metaFreq");
}

bool testRestrictEffects() {
    const std::vector<std::string> snpNames{"rsA", "rsB", "rsC", "rsD"};
    const std::vector<int> remain{2, 0, 3};
    const std::map<std::string, int> metaSnpNameMap{
        {"rsA", 4}, {"rsB", 1}, {"rsC", 0}, {"rsD", 2}
    };
    Eigen::MatrixXd freq(5, 3), beta(5, 3), se(5, 3), N(5, 3);
    freq << 100, 101, 102,
            110, 111, 112,
            120, 121, 122,
            130, 131, 132,
            140, 141, 142;
    beta << 1, 11, 21,
            2, 12, 22,
            3, 13, 23,
            4, 14, 24,
            5, 15, 25;
    se << 0.1, 1.1, 2.1,
          0.2, 1.2, 2.2,
          0.3, 1.3, 2.3,
          0.4, 1.4, 2.4,
          0.5, 1.5, 2.5;
    N << 1001, 1002, 1003,
         2001, 2002, 2003,
         3001, 3002, 3003,
         4001, 4002, 4003,
         5001, 5002, 5003;
    Eigen::VectorXd bzy = Eigen::VectorXd::Constant(7, 99.0);
    Eigen::VectorXd bzySe = Eigen::VectorXd::Constant(6, 99.0);
    Eigen::VectorXd bzyN = Eigen::VectorXd::Constant(5, 99.0);

    PCAdjust::restrictEffects(metaSnpNameMap, snpNames, remain, freq, beta, se, N,
                              bzy, bzySe, bzyN, 2);

    Eigen::MatrixXd expectedFreq(3, 1), expectedBeta(3, 2), expectedSe(3, 2), expectedN(3, 2);
    expectedFreq << 101, 141, 121;
    expectedBeta << 11, 21,
                    15, 25,
                    13, 23;
    expectedSe << 1.1, 2.1,
                  1.5, 2.5,
                  1.3, 2.3;
    expectedN << 1002, 1003,
                 5002, 5003,
                 3002, 3003;
    Eigen::VectorXd expectedBzy(3), expectedBzySe(3), expectedBzyN(3);
    expectedBzy << 1, 5, 3;
    expectedBzySe << 0.1, 0.5, 0.3;
    expectedBzyN << 1001, 5001, 3001;

    if(!check(freq.rows() == 3 && freq.cols() == 1, "PC-adjust restricted frequency dimensions differ") ||
       !check(beta.rows() == 3 && beta.cols() == 2, "PC-adjust restricted beta dimensions differ") ||
       !check(se.rows() == 3 && se.cols() == 2, "PC-adjust restricted SE dimensions differ") ||
       !check(N.rows() == 3 && N.cols() == 2, "PC-adjust restricted sample-size dimensions differ") ||
       !check(bzy.size() == 3 && bzySe.size() == 3 && bzyN.size() == 3,
              "PC-adjust restricted target vector dimensions differ")) return false;
    for(int i = 0; i < 3; i++) {
        if(!check(close(freq(i, 0), expectedFreq(i, 0)), "PC-adjust restricted frequency value differs") ||
           !check(close(bzy(i), expectedBzy(i)), "PC-adjust restricted target beta value differs") ||
           !check(close(bzySe(i), expectedBzySe(i)), "PC-adjust restricted target SE value differs") ||
           !check(close(bzyN(i), expectedBzyN(i)), "PC-adjust restricted target sample size differs")) return false;
        for(int j = 0; j < 2; j++) {
            if(!check(close(beta(i, j), expectedBeta(i, j)), "PC-adjust restricted covariate beta value differs") ||
               !check(close(se(i, j), expectedSe(i, j)), "PC-adjust restricted covariate SE value differs") ||
               !check(close(N(i, j), expectedN(i, j)), "PC-adjust restricted covariate sample size differs")) return false;
        }
    }
    return true;
}

bool testEstimateSampleSize() {
    const std::vector<int> remain{4, 1, 3};
    Eigen::VectorXd freq(6), beta(6), se(6);
    freq << 0.3, 0.2, 0.45, 0.4, 0.1, 0.25;
    beta << 0.8, 0.4, -0.3, 0.3, 0.2, -0.5;
    se << 0.2, 0.1, 0.12, 0.15, 0.08, 0.11;
    const Eigen::VectorXd freqCopy = freq, betaCopy = beta, seCopy = se;
    Eigen::VectorXd sampleSizes = Eigen::VectorXd::Constant(6, 99.0);
    const double Vp = 2.0;

    const double nO = PCAdjust::estimateSampleSize(remain, freq, beta, se, sampleSizes, Vp);

    Eigen::VectorXd expected = Eigen::VectorXd::Zero(6);
    for(int index : remain) {
        const double vf = 2*freqCopy(index)*(1-freqCopy(index));
        expected(index) = (Vp - vf*betaCopy(index)*betaCopy(index)) /
            (vf*seCopy(index)*seCopy(index)) + 1.0;
    }
    if(!check(sampleSizes.size() == 6, "PC-adjust sample-size vector was resized")) return false;
    for(int i = 0; i < sampleSizes.size(); i++) {
        if(!check(close(sampleSizes(i), expected(i)), "PC-adjust per-SNP sample size differs")) return false;
    }
    for(int i : {0, 2, 5}) {
        if(!check(sampleSizes(i) == 0.0, "PC-adjust non-remaining sample size was not zeroed")) return false;
    }
    const double expectedMedian = (expected(2) + expected(3))/2.0;
    return check(close(nO, expectedMedian), "PC-adjust median excluded zeroed entries") &&
        check((freq.array() == freqCopy.array()).all() && (beta.array() == betaCopy.array()).all() &&
              (se.array() == seCopy.array()).all(), "PC-adjust sample-size estimation modified an input");
}

bool testEstimatePcEffect() {
    const std::vector<int> remain{3, 0, 2};
    Eigen::VectorXd bzy(5), bzyFreq(5), bzx(5), bzxFreq(5), bzxN(5);
    bzy << 0.7, -0.2, 0.4, -0.6, 0.9;
    bzyFreq << 0.25, 0.4, 0.1, 0.3, 0.2;
    bzx << 1.1, 0.8, -0.5, 1.4, 0.6;
    bzxFreq << 0.2, 0.5, 0.3, 0.4, 0.1;
    bzxN << 1000.0, 1100.0, 900.0, 1200.0, 1050.0;
    const Eigen::VectorXd bzyCopy = bzy, bzyFreqCopy = bzyFreq, bzxCopy = bzx;
    const Eigen::VectorXd bzxFreqCopy = bzxFreq, bzxNCopy = bzxN;
    const double nO = 1400.0;
    const int totalMarkerCount = 7;
    const double eigenvalue = 2.5;

    double expectedSum = 0.0;
    Eigen::VectorXd expectedBzx = bzxCopy;
    for(int index : remain) {
        const double vf1 = 2*bzxFreqCopy(index)*(1-bzxFreqCopy(index));
        const double vf2 = 2*bzyFreqCopy(index)*(1-bzyFreqCopy(index));
        const double b1 = std::sqrt(vf1)*bzxCopy(index);
        const double b2 = std::sqrt(vf2)*bzyCopy(index);
        expectedSum += b1*b2*bzxNCopy(index);
        expectedBzx(index) = b1;
    }
    const double expected = expectedSum*(nO/((double)totalMarkerCount*eigenvalue));
    const double actual = PCAdjust::estimatePcEffect(
        remain, bzy, bzyFreq, bzx, bzxFreq, bzxN, nO, totalMarkerCount, eigenvalue);

    if(!check(close(actual, expected), "PC-adjust bxy sum or scaling differs")) return false;
    for(int i = 0; i < bzx.size(); i++) {
        if(!check(close(bzx(i), expectedBzx(i)), "PC-adjust bzx standardization or mutation differs")) return false;
    }
    return check(bzx(1) == bzxCopy(1) && bzx(4) == bzxCopy(4),
                 "PC-adjust effect estimation modified a non-remaining bzx entry") &&
        check((bzy.array() == bzyCopy.array()).all() &&
              (bzyFreq.array() == bzyFreqCopy.array()).all() &&
              (bzxFreq.array() == bzxFreqCopy.array()).all() &&
              (bzxN.array() == bzxNCopy.array()).all(),
              "PC-adjust effect estimation modified an input other than bzx");
}

bool testWindowEnd() {
    const std::vector<int> remain{0, 1, 2};
    const std::vector<int> chromosomes{1, 1, 1};
    const std::vector<int> positions{100, 200, 300};
    if(!check(PCAdjust::windowEnd(-1, remain, chromosomes, positions, 1000) == 2,
              "PC-adjust negative window start did not return the final SNP") ||
       !check(PCAdjust::windowEnd(3, remain, chromosomes, positions, 1000) == 2,
              "PC-adjust too-large window start did not return the final SNP")) return false;

    const std::vector<int> singleton{0};
    if(!check(PCAdjust::windowEnd(0, singleton, chromosomes, positions, 1000) == 0,
              "PC-adjust singleton window end differs")) return false;

    const std::vector<int> contiguousPositions{100, 200, 300, 400};
    const std::vector<int> contiguousRemain{0, 1, 2, 3};
    const std::vector<int> contiguousChromosomes{1, 1, 1, 1};
    if(!check(PCAdjust::windowEnd(0, contiguousRemain, contiguousChromosomes, contiguousPositions, 150) == 1,
              "PC-adjust contiguous same-chromosome window end differs") ||
       !check(PCAdjust::windowEnd(0, remain, chromosomes, positions, 100) == 0,
              "PC-adjust window included a SNP at exactly the window size")) return false;

    const std::vector<int> chromosomeBreak{1, 2};
    const std::vector<int> chromosomeBreakRemain{0, 1};
    if(!check(PCAdjust::windowEnd(0, chromosomeBreakRemain, chromosomeBreak, positions, 1000) == 0,
              "PC-adjust window crossed a chromosome boundary")) return false;

    return check(PCAdjust::windowEnd(0, remain, chromosomes, positions, 1000) == 2,
                 "PC-adjust window did not stop at the end of data");
}

}

int main() {
    return testWriteAdjusted() && testUpdateSnpFreq() && testRestrictEffects() && testEstimateSampleSize() && testEstimatePcEffect() && testWindowEnd() ? 0 : 1;
}
