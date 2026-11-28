#ifndef MBAT_H
#define MBAT_H

#include "analysis/SBAT.h"

#include <Eigen/Dense>

#include <functional>
#include <string>
#include <vector>

namespace MBAT {
    struct AssociationResult {
        int eigenvalueCount;
        double chisq;
        double pvalue;
    };

    struct SetResult {
        int count;
        double fastbatChisq;
        double fastbatPvalue;
        int eigenvalueCount;
        double mbatChisq;
        double mbatPvalue;
        double combinedPvalue;
        double topPvalue;
        std::string topName;
        std::vector<int> subset;
        bool multiSNP;
    };

    double combinedPvalue(double mbatPvalue, double fastbatPvalue);
    void svdDecomposition(Eigen::MatrixXf &matrix, double proportion, int &eigenvalueCount,
                          Eigen::VectorXd &eigenvaluesUsed, Eigen::MatrixXd &vectorsUsed);
    AssociationResult association(Eigen::MatrixXf &correlation, double proportion,
                                  const Eigen::VectorXd &zscores);
    AssociationResult singletonAssociation(double zscore);
    SetResult evaluateSet(const std::vector<int> &indices, const std::vector<std::string> &snpNames,
                          const std::vector<double> &snpPvalues, const std::vector<double> &beta,
                          const std::vector<double> &betaSe, const std::vector<double> &snpChisq,
                          double gamma, double cutoff,
                          const std::function<SBAT::Result(const std::vector<int> &)> &lambdaCalculator);
}

#endif
