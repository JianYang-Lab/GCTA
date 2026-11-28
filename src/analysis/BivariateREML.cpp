#include "infra/cpu.h"

#include "analysis/BivariateREML.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstdint>
#include <vector>

namespace {

template<typename Scalar>
bool computInverseLogdetLDLT(BivariateREML::Matrix<Scalar> &matrix, double &logdet) {
    uint64_t n = matrix.cols();
    double* matrix_mkl = new double[n * n];

    #pragma omp parallel for
    for (uint64_t j = 0; j < n; j++) {
        for (uint64_t i = 0; i < n; i++) {
            matrix_mkl[i * n + j] = matrix(i, j);
        }
    }

    // MKL's Cholesky decomposition
    int info = 0, int_n = (int) n;
    char uplo = 'L';
#if GCTA_CPU_x86
    dpotrf(&uplo, &int_n, matrix_mkl, &int_n, &info);
#else
    dpotrf_(&uplo, &int_n, matrix_mkl, &int_n, &info);
#endif
    if (info < 0){
        LOGGER.e(0, "Cholesky decomposition failed. Invalid values found in the matrix.\n");
    }else if (info > 0){
        delete[] matrix_mkl;
        return false;
    }else {
        logdet = 0.0;
        for (uint64_t i = 0; i < n; i++) {
            double d_buf = matrix_mkl[i * n + i];
            logdet += log(d_buf * d_buf);
        }

        // Calculate V inverse
#if GCTA_CPU_x86
        dpotri(&uplo, &int_n, matrix_mkl, &int_n, &info);
#else
        dpotri_(&uplo, &int_n, matrix_mkl, &int_n, &info);
#endif
        if (info < 0){
            LOGGER.e(0, "invalid values found in the variance-covariance (V) matrix.\n");
        }else if (info > 0){
            delete[] matrix_mkl;
            return false;
        }else {
            #pragma omp parallel for
            for (uint64_t j = 0; j < n; j++) {
                for (uint64_t i = 0; i <= j; i++) matrix(i, j) = matrix(j, i) = matrix_mkl[i * n + j];
            }
        }
    }

    delete[] matrix_mkl;

    return true;
}

template<typename Scalar>
bool computInverseLogdetLU(BivariateREML::Matrix<Scalar> &matrix, double &logdet) {
    unsigned long n = matrix.cols();
    double* matrix_mkl = new double[n * n];

    #pragma omp parallel for
    for (uint64_t i = 0; i < n; i++) {
        for (uint64_t j = 0; j < n; j++) {
            matrix_mkl[i * n + j] = matrix(i, j);
        }
    }

    int N = (int) n;
    int *IPIV = new int[n + 1];
    int LWORK = N*N;
    double *WORK = new double[n * n];
    int INFO;
#if GCTA_CPU_x86
    dgetrf(&N, &N, matrix_mkl, &N, IPIV, &INFO);
#else
    dgetrf_(&N, &N, matrix_mkl, &N, IPIV, &INFO);
#endif
    if (INFO < 0) LOGGER.e(0, "LU decomposition failed. Invalid values found in the matrix.\n");
    else if (INFO > 0) {
        delete[] matrix_mkl;
        delete[] IPIV;
        delete[] WORK;
        return false;
    } else {
        logdet = 0.0;
        for (uint64_t i = 0; i < n; i++) {
            double d_buf = matrix_mkl[i * n + i];
            logdet += log(fabs(d_buf));
        }

        // Calculate V inverse
#if GCTA_CPU_x86
        dgetri(&N, matrix_mkl, &N, IPIV, WORK, &LWORK, &INFO);
#else
        dgetri_(&N, matrix_mkl, &N, IPIV, WORK, &LWORK, &INFO);
#endif
        if (INFO < 0){
            LOGGER.e(0, "invalid values found in the variance-covariance (V) matrix.\n");
        }else if (INFO > 0){
            delete[] matrix_mkl;
            delete[] IPIV;
            delete[] WORK;
            return false;
        }else {
            #pragma omp parallel for
            for (uint64_t j = 0; j < n; j++) {
                for (uint64_t i = 0; i <= j; i++) matrix(i, j) = matrix(j, i) = matrix_mkl[i * n + j];
            }
        }
    }

    delete[] matrix_mkl;
    delete[] IPIV;
    delete[] WORK;

    return true;
}

}

template<typename Scalar>
bool BivariateREML::invertV(const std::vector<Sparse<Scalar>> &sparseComponents,
                            const std::vector<int> &componentIndices, int sampleCount,
                            const Vector<Scalar> &previousVariance,
                            Matrix<Scalar> &inverse, double &logdet, int &method) {
    logdet = 0.0;
    inverse = Matrix<Scalar>::Zero(sampleCount, sampleCount);

    for(int i = 0; i < static_cast<int>(componentIndices.size()); i++) {
        double cur_varcmp = previousVariance[i];
        #pragma omp parallel for
        for(int k = 0; k < sparseComponents[componentIndices[i]].outerSize(); ++k) {
            for(typename Sparse<Scalar>::InnerIterator it(sparseComponents[componentIndices[i]], k); it; ++it) {
                inverse(it.row(), it.col()) += it.value() * cur_varcmp;
            }
        }
    }

    if(method == 0) {
        if(!computInverseLogdetLDLT(inverse, logdet)) {
            method = 1;
        }
    }
    if(method == 1) {
        if(!computInverseLogdetLU(inverse, logdet)) LOGGER.e(0, "the variance-covariance matrix V is not invertible.");
    }
    return true;
}

template bool BivariateREML::invertV<float>(const std::vector<Sparse<float>> &,
    const std::vector<int> &, int, const Vector<float> &, Matrix<float> &, double &, int &);
template bool BivariateREML::invertV<double>(const std::vector<Sparse<double>> &,
    const std::vector<int> &, int, const Vector<double> &, Matrix<double> &, double &, int &);
