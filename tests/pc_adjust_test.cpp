#include "analysis/PCAdjust.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iostream>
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

}

int main() {
    return testEstimateSampleSize() && testEstimatePcEffect() ? 0 : 1;
}
