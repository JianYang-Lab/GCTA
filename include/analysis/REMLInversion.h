#ifndef REML_INVERSION_H
#define REML_INVERSION_H

#include <Eigen/Dense>

#include <vector>

namespace REMLInversion {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

struct Policy {
    int method = 0;
    int diagonalAdjustment = 0;
    double diagonalMultiplier = 0.01;
};

template <typename Scalar>
bool invertV(const std::vector<Matrix<Scalar>>& components,
             const std::vector<int>& componentIndices, int sampleCount,
             const Vector<Scalar>& variance, const Policy& policy,
             Matrix<Scalar>& inverse, double& logdet);

template <typename Scalar>
double invertP(const Matrix<Scalar>& inverseV, const Matrix<Scalar>& covariates,
               const Policy& policy, Matrix<Scalar>& inverseVX,
               Matrix<Scalar>& inverseXtVX, Matrix<Scalar>& projection);

extern template bool invertV<float>(const std::vector<Matrix<float>>&,
                                    const std::vector<int>&, int, const Vector<float>&, const Policy&,
                                    Matrix<float>&, double&);
extern template bool invertV<double>(const std::vector<Matrix<double>>&,
                                     const std::vector<int>&, int, const Vector<double>&, const Policy&,
                                     Matrix<double>&, double&);

extern template double invertP<float>(const Matrix<float>&, const Matrix<float>&,
                                      const Policy&, Matrix<float>&, Matrix<float>&, Matrix<float>&);
extern template double invertP<double>(const Matrix<double>&, const Matrix<double>&,
                                       const Policy&, Matrix<double>&, Matrix<double>&, Matrix<double>&);
} // namespace REMLInversion

#endif
