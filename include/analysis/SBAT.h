#ifndef SBAT_H
#define SBAT_H

#include <Eigen/Dense>

#include <functional>
#include <string>
#include <vector>

namespace SBAT {
    struct Result {
        Eigen::MatrixXf correlation;
        std::vector<int> subset;
        int count;
        Eigen::VectorXd eigenvalues;
    };

    struct Segment {
        std::vector<int> indices;
        int chromosome;
        int start;
        int end;
    };

    struct FastBATResult {
        double chisq;
        double pvalue;
    };

    struct SetResult {
        int count;
        double chisq;
        double pvalue;
        double topPvalue;
        std::string topName;
        std::vector<int> subset;
        bool multiSNP;
    };

    std::vector<int> removeCorrelated(const Eigen::MatrixXf &correlation, double cutoff);
    Result calculateLambda(const Eigen::MatrixXf &genotypes, double cutoff);
    FastBATResult evaluateFastBAT(const std::vector<double> &chisq, double initialChisq, double cutoff,
                                  const Result &lambda);
    SetResult evaluateSet(const std::vector<int> &indices, const std::vector<std::string> &snpNames,
                          const std::vector<double> &snpPvalues, const std::vector<double> &snpChisq,
                          double cutoff, const std::function<Result(const std::vector<int> &)> &lambdaCalculator);
    std::vector<Segment> makeSegments(const std::vector<int> &include, const std::vector<int> &chromosomes,
                                      const std::vector<int> &positions, int segmentSize);
}

#endif
