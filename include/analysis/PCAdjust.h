#ifndef PCADJUST_H
#define PCADJUST_H

#include <Eigen/Dense>

#include <iosfwd>
#include <map>
#include <string>
#include <vector>

namespace PCAdjust {
    struct AdjustedRecord {
        std::string SNP;
        std::string A1;
        std::string A2;
        double freq;
        double b;
        double se;
        double p;
        double N;
        double bC;
        double bzx;
    };

    void writeAdjusted(std::ostream &out, const std::vector<AdjustedRecord> &records);
    int windowEnd(int start, const std::vector<int> &remain, const std::vector<int> &chromosomes,
                  const std::vector<int> &positions, int windowSize);
    std::vector<std::string> updateSnpFreq(const std::vector<std::string> &metaNames,
                                           const std::vector<int> &remain,
                                           const std::map<std::string, int> &snpNameMap,
                                           const std::vector<double> &referenceFreq,
                                           Eigen::MatrixXd &metaFreq,
                                           const std::vector<std::vector<bool>> &snpFlags, int npheno);
    void restrictEffects(const std::map<std::string, int> &metaSnpNameMap,
                         const std::vector<std::string> &snpNames, const std::vector<int> &remain,
                         Eigen::MatrixXd &freq, Eigen::MatrixXd &beta, Eigen::MatrixXd &se,
                         Eigen::MatrixXd &N, Eigen::VectorXd &bzy, Eigen::VectorXd &bzySe,
                         Eigen::VectorXd &bzyN, int ncovar);
    double estimateSampleSize(const std::vector<int> &remain, const Eigen::VectorXd &freq,
                              const Eigen::VectorXd &beta, const Eigen::VectorXd &se,
                              Eigen::VectorXd &sampleSizes, double Vp);
    double estimatePcEffect(const std::vector<int> &remain, const Eigen::VectorXd &bzy,
                            const Eigen::VectorXd &bzyFreq, Eigen::VectorXd &bzx,
                            const Eigen::VectorXd &bzxFreq, const Eigen::VectorXd &bzxN,
                            double nO, int totalMarkerCount, double eigenvalue);
}

#endif
