#ifndef SBAT_H
#define SBAT_H

#include <Eigen/Dense>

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

    std::vector<int> removeCorrelated(const Eigen::MatrixXf &correlation, double cutoff);
    Result calculateLambda(const Eigen::MatrixXf &genotypes, double cutoff);
    FastBATResult evaluateFastBAT(const std::vector<double> &chisq, double initialChisq, double cutoff,
                                  const Result &lambda);
    std::vector<Segment> makeSegments(const std::vector<int> &include, const std::vector<int> &chromosomes,
                                      const std::vector<int> &positions, int segmentSize);
}

#endif
