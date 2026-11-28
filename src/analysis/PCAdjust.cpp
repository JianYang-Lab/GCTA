#include "analysis/PCAdjust.h"

#include "infra/CommFunc.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <vector>

double PCAdjust::estimateSampleSize(const std::vector<int> &remain, const Eigen::VectorXd &freq,
                                    const Eigen::VectorXd &beta, const Eigen::VectorXd &se,
                                    Eigen::VectorXd &sampleSizes, double Vp) {
    int i = 0, m1 = remain.size(), m2 = sampleSizes.size();

    sampleSizes.resize(m2); sampleSizes.setZero(m2);
    for(i = 0; i < m1; i++) {
        double vf = 2*freq(remain[i])*(1-freq(remain[i]));
        sampleSizes(remain[i]) = (Vp - vf*beta(remain[i])*beta(remain[i]))/(vf*se(remain[i])*se(remain[i])) + 1.0;
    }

    Eigen::VectorXd sampleSizesSorted(sampleSizes);
    std::stable_sort(sampleSizesSorted.data(), sampleSizesSorted.data()+m2);
    double nO = CommFunc::quantile(sampleSizesSorted, 0.50);

    return nO;
}

double PCAdjust::estimatePcEffect(const std::vector<int> &remain, const Eigen::VectorXd &bzy,
                                  const Eigen::VectorXd &bzyFreq, Eigen::VectorXd &bzx,
                                  const Eigen::VectorXd &bzxFreq, const Eigen::VectorXd &bzxN,
                                  double nO, int totalMarkerCount, double eigenvalue) {
    int i = 0, m = remain.size();
    double bxy = 0.0;

    for(i = 0; i < m; i++) {
        double vf1 = 2*bzxFreq(remain[i])*(1-bzxFreq(remain[i]));
        double vf2 = 2*bzyFreq(remain[i])*(1-bzyFreq(remain[i]));
        double b1 = sqrt(vf1)*bzx(remain[i]), b2 = sqrt(vf2)*bzy(remain[i]);
        bxy += b1*b2*bzxN(remain[i]);
        bzx(remain[i]) = b1;
    }
    bxy *= nO/((double)totalMarkerCount*eigenvalue);

    return bxy;
}
