#ifndef GRM_ALIGNMENT_H
#define GRM_ALIGNMENT_H

#include "data/io/DenseGRM.h"

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace GRMAlignment {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    struct Source {
        std::string prefix;
        std::vector<std::string> ids;
        DenseGRM::MatrixData data;
    };

    void align(const std::string &grmListFile, bool binary);

    std::vector<DenseGRM::MatrixData> write(
        const std::vector<Source> &sources,
        const std::vector<std::string> &familyIds,
        const std::vector<std::string> &individualIds,
        const std::vector<int> &keep);

    template<typename Scalar>
    Matrix<Scalar> copyMatrix(const Matrix<Scalar> &source, const std::vector<int> &kp);

    template<typename Scalar>
    Matrix<Scalar> alignMatrix(const Matrix<Scalar> &source, const std::vector<int> &kp);

    extern template Matrix<float> copyMatrix<float>(const Matrix<float> &, const std::vector<int> &);
    extern template Matrix<double> copyMatrix<double>(const Matrix<double> &, const std::vector<int> &);
    extern template Matrix<float> alignMatrix<float>(const Matrix<float> &, const std::vector<int> &);
    extern template Matrix<double> alignMatrix<double>(const Matrix<double> &, const std::vector<int> &);
}

#endif
