#ifndef GRM_BUILDER_H
#define GRM_BUILDER_H

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace GRMBuilder {
    struct Input {
        Eigen::MatrixXf &genotypes;
        Eigen::MatrixXd &matrix;
        Eigen::MatrixXf &counts;
        const std::vector<int> &include;
        const std::vector<int> &keep;
        const std::vector<double> &mu;
        Eigen::VectorXd &markerSd;
        bool dominance;
        bool xChromosome;
        bool inbred;
        bool outputBinary;
        int method;
        bool mlma;
        bool f3;
        bool haveMissing;
        bool dosage;
        const std::vector<std::string> &familyIds;
        const std::vector<std::string> &individualIds;
        const std::string &outputPrefix;
    };

    void build(Input &input);
}

#endif
