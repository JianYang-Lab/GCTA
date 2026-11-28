#ifndef PCADJUST_H
#define PCADJUST_H

#include <Eigen/Dense>

#include <functional>
#include <iosfwd>
#include <map>
#include <string>
#include <vector>

namespace PCAdjust {
    struct Input {
        const std::vector<int> &include;
        const std::vector<int> &chromosomes;
        const std::vector<int> &positions;
        const Eigen::MatrixXd &metaBeta;
        const Eigen::MatrixXd &metaN;
        const std::vector<double> &eigenvalues;
        int sampleCount;
        int windowSize;
    };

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
    void readFirstColumn(std::istream &input, const std::function<void(int)> &warn,
                         const std::function<void(const std::string &)> &consume);
    void adjust(const Input &input,
                const std::function<void(int, Eigen::VectorXd &)> &readGenotype,
                const Eigen::VectorXd &bzy, const Eigen::VectorXd &bxyHat,
                Eigen::VectorXd &bzyAdj, Eigen::VectorXd &bzxHat);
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
