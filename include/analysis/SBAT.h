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

    std::vector<int> removeCorrelated(const Eigen::MatrixXf &correlation, double cutoff);
    Result calculateLambda(const Eigen::MatrixXf &genotypes, double cutoff);
    std::vector<Segment> makeSegments(const std::vector<int> &include, const std::vector<int> &chromosomes,
                                      const std::vector<int> &positions, int segmentSize);
}

#endif
