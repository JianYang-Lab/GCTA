#ifndef MBAT_H
#define MBAT_H

#include <Eigen/Dense>

namespace MBAT {
    struct AssociationResult {
        int eigenvalueCount;
        double chisq;
        double pvalue;
    };

    double combinedPvalue(double mbatPvalue, double fastbatPvalue);
    void svdDecomposition(Eigen::MatrixXf &matrix, double proportion, int &eigenvalueCount,
                          Eigen::VectorXd &eigenvaluesUsed, Eigen::MatrixXd &vectorsUsed);
    AssociationResult association(Eigen::MatrixXf &correlation, double proportion,
                                  const Eigen::VectorXd &zscores);
    AssociationResult singletonAssociation(double zscore);
}

#endif
