#ifndef MBAT_H
#define MBAT_H

#include <Eigen/Dense>

namespace MBAT {
    double combinedPvalue(double mbatPvalue, double fastbatPvalue);
    void svdDecomposition(Eigen::MatrixXf &matrix, double proportion, int &eigenvalueCount,
                          Eigen::VectorXd &eigenvaluesUsed, Eigen::MatrixXd &vectorsUsed);
}

#endif
