// The GRM geometry is $XX^T$ over the standardized marker matrix $X$ with an
// odd sample count and a wide marker count. Under MKL the linked backend and
// the Eigen expression the GRM path uses reach the same kernel, so the two
// products must match bit-for-bit in both precisions, while every backend
// agrees with the expression to its precision (tests/gemm_test.cpp).
#include "linalg/Buffer.hpp"
#include "linalg/Gemm.h"
#include <Eigen/Dense>

#include <cstring>
#include <iostream>

int main() {
    using gcta_linalg::Transpose;
    const Eigen::Index GRM_SAMPLES = 257;
    const Eigen::Index GRM_MARKERS = 96;
    Eigen::MatrixXf markers = Eigen::MatrixXf::Random(GRM_SAMPLES, GRM_MARKERS);
    const Eigen::MatrixXf expected_grm = markers * markers.transpose();
    gcta_linalg::Buffer<float> grm(GRM_SAMPLES, GRM_SAMPLES);
    gcta_linalg::gemm(gcta_linalg::ExecutionContext{}, gcta_linalg::ConstMatrixView<float>(markers),
                      gcta_linalg::ConstMatrixView<float>(markers), grm.view(), Transpose::No, Transpose::Yes);
    if (std::memcmp(grm.view().data(), expected_grm.data(),
                    static_cast<std::size_t>(GRM_SAMPLES * GRM_SAMPLES) * sizeof(float)) != 0) {
        std::cerr << "float GRM geometry differs bitwise from the Eigen expression\n";
        return 6;
    }

    const Eigen::MatrixXd markers_double = Eigen::MatrixXd::Random(GRM_SAMPLES, GRM_MARKERS);
    const Eigen::MatrixXd expected_grm_double = markers_double * markers_double.transpose();
    gcta_linalg::Buffer<double> grm_double(GRM_SAMPLES, GRM_SAMPLES);
    gcta_linalg::gemm(gcta_linalg::ExecutionContext{}, gcta_linalg::ConstMatrixView<double>(markers_double),
                      gcta_linalg::ConstMatrixView<double>(markers_double), grm_double.view(), Transpose::No,
                      Transpose::Yes);
    if (std::memcmp(grm_double.view().data(), expected_grm_double.data(),
                    static_cast<std::size_t>(GRM_SAMPLES * GRM_SAMPLES) * sizeof(double)) != 0) {
        std::cerr << "double GRM geometry differs bitwise from the Eigen expression\n";
        return 7;
    }

    std::cout << "gemm_mkl_test: all checks passed\n";
    return 0;
}
