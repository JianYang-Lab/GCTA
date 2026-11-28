#ifndef PCADJUST_H
#define PCADJUST_H

#include <Eigen/Dense>

#include <vector>

namespace PCAdjust {
    double estimateSampleSize(const std::vector<int> &remain, const Eigen::VectorXd &freq,
                              const Eigen::VectorXd &beta, const Eigen::VectorXd &se,
                              Eigen::VectorXd &sampleSizes, double Vp);
    double estimatePcEffect(const std::vector<int> &remain, const Eigen::VectorXd &bzy,
                            const Eigen::VectorXd &bzyFreq, Eigen::VectorXd &bzx,
                            const Eigen::VectorXd &bzxFreq, const Eigen::VectorXd &bzxN,
                            double nO, int totalMarkerCount, double eigenvalue);
}

#endif
