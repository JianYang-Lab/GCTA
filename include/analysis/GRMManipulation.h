#ifndef GRM_MANIPULATION_H
#define GRM_MANIPULATION_H

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace GRMManipulation {
    std::vector<std::string> correlatedSamples(
        const Eigen::MatrixXd &matrix, const std::vector<int> &keep,
        const std::vector<std::string> &familyIds,
        const std::vector<std::string> &individualIds, double cutoff);
    void subset(Eigen::MatrixXd &matrix, const std::vector<int> &keep);
    void subset(Eigen::MatrixXf &matrix, const std::vector<int> &keep);
    void adjust(Eigen::MatrixXd &matrix, const Eigen::MatrixXf &counts,
                const std::vector<int> &keep, double factor);
    void dosageCompensate(Eigen::MatrixXd &matrix, const std::vector<int> &keep,
                          const std::vector<int> &sex, int mode);
}

#endif
