#include "infra/fortran_blas.h"

#include "analysis/reml/BivariateREML.h"

#include "analysis/reml/REMLBending.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

template <typename Scalar>
bool computInverseLogdetLDLT(BivariateREML::Matrix<Scalar>& matrix, double& logdet) {
    uint64_t dimension = matrix.cols();
    auto* matrix_mkl = new double[dimension * dimension];

    #pragma omp parallel for
    for (uint64_t j = 0; j < dimension; j++) {
        for (uint64_t i = 0; i < dimension; i++) {
            matrix_mkl[i * dimension + j] = matrix(i, j);
        }
    }

    // MKL's Cholesky decomposition
    int info = 0, int_n = (int)dimension;
    char uplo = 'L';
#if GCTA_CPU_x86
    dpotrf(&uplo, &int_n, matrix_mkl, &int_n, &info);
#else
    dpotrf_(&uplo, &int_n, matrix_mkl, &int_n, &info);
#endif
    if (info < 0) {
        LOGGER.e(0, "Cholesky decomposition failed. Invalid values found in the matrix.\n");
    } else if (info > 0) {
        delete[] matrix_mkl;
        return false;
    } else {
        logdet = 0.0;
        for (uint64_t i = 0; i < dimension; i++) {
            double diagonal_value = matrix_mkl[i * dimension + i];
            logdet += log(diagonal_value * diagonal_value);
        }

        // Calculate V inverse
#if GCTA_CPU_x86
        dpotri(&uplo, &int_n, matrix_mkl, &int_n, &info);
#else
        dpotri_(&uplo, &int_n, matrix_mkl, &int_n, &info);
#endif
        if (info < 0) {
            LOGGER.e(0, "invalid values found in the variance-covariance (V) matrix.\n");
        } else if (info > 0) {
            delete[] matrix_mkl;
            return false;
        } else {
            #pragma omp parallel for
            for (uint64_t j = 0; j < dimension; j++) {
                for (uint64_t i = 0; i <= j; i++) matrix(i, j) = matrix(j, i) = matrix_mkl[i * dimension + j];
            }
        }
    }

    delete[] matrix_mkl;

    return true;
}

template <typename Scalar>
bool computInverseLogdetLU(BivariateREML::Matrix<Scalar>& matrix, double& logdet) {
    unsigned long dimension = matrix.cols();
    auto* matrix_mkl = new double[dimension * dimension];

    #pragma omp parallel for
    for (uint64_t i = 0; i < dimension; i++) {
        for (uint64_t j = 0; j < dimension; j++) {
            matrix_mkl[i * dimension + j] = matrix(i, j);
        }
    }

    int lapackDimension = (int)dimension;
    auto* IPIV = new int[dimension + 1];
    int LWORK = lapackDimension * lapackDimension;
    auto* WORK = new double[dimension * dimension];
    int INFO;
#if GCTA_CPU_x86
    dgetrf(&lapackDimension, &lapackDimension, matrix_mkl, &lapackDimension, IPIV, &INFO);
#else
    dgetrf_(&lapackDimension, &lapackDimension, matrix_mkl, &lapackDimension, IPIV, &INFO);
#endif
    if (INFO < 0) LOGGER.e(0, "LU decomposition failed. Invalid values found in the matrix.\n");
    else if (INFO > 0) {
        delete[] matrix_mkl;
        delete[] IPIV;
        delete[] WORK;
        return false;
    } else {
        logdet = 0.0;
        for (uint64_t i = 0; i < dimension; i++) {
            double diagonal_value = matrix_mkl[i * dimension + i];
            logdet += log(fabs(diagonal_value));
        }

        // Calculate V inverse
#if GCTA_CPU_x86
        dgetri(&lapackDimension, matrix_mkl, &lapackDimension, IPIV, WORK, &LWORK, &INFO);
#else
        dgetri_(&lapackDimension, matrix_mkl, &lapackDimension, IPIV, WORK, &LWORK, &INFO);
#endif
        if (INFO < 0) {
            LOGGER.e(0, "invalid values found in the variance-covariance (V) matrix.\n");
        } else if (INFO > 0) {
            delete[] matrix_mkl;
            delete[] IPIV;
            delete[] WORK;
            return false;
        } else {
            #pragma omp parallel for
            for (uint64_t j = 0; j < dimension; j++) {
                for (uint64_t i = 0; i <= j; i++) matrix(i, j) = matrix(j, i) = matrix_mkl[i * dimension + j];
            }
        }
    }

    delete[] matrix_mkl;
    delete[] IPIV;
    delete[] WORK;

    return true;
}

} // namespace

BivariateREML::ComponentPlan BivariateREML::makeComponentPlan(
    int geneticComponentCount, int n1, int n2, bool ignoreCe) {
    ComponentPlan plan;
    plan.n1 = n1;
    plan.n2 = n2;

    const int geneticCount = 3 * geneticComponentCount;
    for (int k = 0; k < geneticComponentCount; k++) {
        const int pos = 3 * k;
        plan.correlation.trait1.push_back(pos);
        plan.correlation.trait2.push_back(pos + 1);
        plan.correlation.covariance.push_back(pos + 2);
    }
    plan.correlation.trait1.push_back(geneticCount);
    plan.correlation.trait2.push_back(geneticCount + 1);
    if (!ignoreCe) plan.correlation.covariance.push_back(geneticCount + 2);

    const int componentCount = geneticCount + (ignoreCe ? 2 : 3);
    plan.componentIndices.resize(componentCount);
    for (int i = 0; i < componentCount; i++) {
        plan.componentIndices[i] = i;
    }

    for (int k = 0; k < geneticComponentCount; k++) {
        plan.reserve.emplace_back(n1, 0);
        plan.reserve.emplace_back(0, n2);
        plan.reserve.emplace_back(n2, n1);
    }
    plan.reserve.emplace_back(1, 0);
    plan.reserve.emplace_back(0, 1);
    if (!ignoreCe) plan.reserve.emplace_back(n2, n1);

    return plan;
}

template <typename Scalar>
void BivariateREML::reserveComponents(Components<Scalar>& components,
                                      const ComponentPlan& plan) {
    const int size = plan.n1 + plan.n2;
    const auto componentCount = static_cast<int>(plan.componentIndices.size());
    components.resize(componentCount, Sparse<Scalar>(size, size));

    std::vector<int> capacity(size);
    for (int i = 0; i < componentCount; i++) {
        std::fill(capacity.begin(), capacity.begin() + plan.n1,
                  plan.reserve[i].first);
        std::fill(capacity.begin() + plan.n1, capacity.end(),
                  plan.reserve[i].second);
        components[i].reserve(capacity);
    }
}

template <typename Scalar>
void BivariateREML::constrainCorrelation(Vector<Scalar>& varcmp,
                                         const CorrelationLayout& layout,
                                         bool ignoreResidualCovariance,
                                         double diagonalScale) {
    static int count = 0;
    const auto covarianceCount = static_cast<int>(layout.covariance.size());
    int varianceOffset = static_cast<int>(layout.trait1.size()) - covarianceCount;
    if (ignoreResidualCovariance) varianceOffset--;

    for (int cPos = covarianceCount - 1; cPos >= 0; cPos--) {
        const int vPos = cPos + varianceOffset;
        Matrix<Scalar> covarianceMatrix(2, 2);
        covarianceMatrix(0, 0) = varcmp[layout.trait1[vPos]];
        covarianceMatrix(1, 1) = varcmp[layout.trait2[vPos]];
        covarianceMatrix(0, 1) = covarianceMatrix(1, 0) = varcmp[layout.covariance[cPos]];

        Eigen::SelfAdjointEigenSolver<Matrix<Scalar>> eigensolver(covarianceMatrix);
        Vector<Scalar> eval = eigensolver.eigenvalues();
        if (eval.minCoeff() <= static_cast<Scalar>(0.0)) {
            if (count == 0) {
                LOGGER << "Note: to constrain the correlation being from -1 to 1, a genetic (or residual) variance-covariance matrix is bended to be positive definite. In this case, the SE is unreliable." << std::endl;
                count++;
            }
            REMLBending::bendEigenvalues(eval, diagonalScale);
            covarianceMatrix = eigensolver.eigenvectors() * eval.asDiagonal() *
                               eigensolver.eigenvectors().transpose();
            varcmp[layout.trait1[vPos]] = covarianceMatrix(0, 0);
            varcmp[layout.trait2[vPos]] = covarianceMatrix(1, 1);
            varcmp[layout.covariance[cPos]] = covarianceMatrix(0, 1);
        }
    }
}

template <typename Scalar>
void BivariateREML::calculateCorrelation(const Vector<Scalar>& varcmp,
                                         const Matrix<Scalar>& information,
                                         const CorrelationLayout& layout,
                                         Vector<Scalar>& rg,
                                         Vector<Scalar>& rgVariance,
                                         std::vector<std::string>& rgNames) {
    const int componentCount = static_cast<int>(layout.trait1.size()) - 1;
    rg = Vector<Scalar>::Zero(componentCount);
    rgVariance = rg;

    for (int i = 0; i < componentCount; i++) {
        const double V1 = varcmp[layout.trait1[i]];
        const double V2 = varcmp[layout.trait2[i]];
        const double covarianceValue = varcmp[layout.covariance[i]];
        const double VarV1 = information(layout.trait1[i], layout.trait1[i]);
        const double VarV2 = information(layout.trait2[i], layout.trait2[i]);
        const double VarC = information(layout.covariance[i], layout.covariance[i]);
        const double CovV1V2 = information(layout.trait1[i], layout.trait2[i]);
        const double CovV1C = information(layout.trait1[i], layout.covariance[i]);
        const double CovV2C = information(layout.trait2[i], layout.covariance[i]);
        if (V1 * V2 > 0) {
            rg[i] = std::sqrt(V1 * V2);
            if (rg[i] > 0) rg[i] = covarianceValue / rg[i];
            rgVariance[i] = rg[i] * rg[i] * (VarV1 / (4 * V1 * V1) + VarV2 / (4 * V2 * V2) + VarC / (covarianceValue * covarianceValue) + CovV1V2 / (2 * V1 * V2) - CovV1C / (V1 * covarianceValue) - CovV2C / (V2 * covarianceValue));
        }

        if (layout.trait1.size() == 2) rgNames.emplace_back("rG");
        else {
            std::stringstream strstrm;
            strstrm << "rG" << i + 1;
            rgNames.push_back(strstrm.str());
        }
    }
}

template <typename Scalar>
void BivariateREML::fillGeneticComponents(const Matrix<Scalar>& grm,
                                          const std::vector<int>& rowMap,
                                          const std::vector<int>& columnMap,
                                          const std::vector<int>& nms1,
                                          const std::vector<int>& nms2,
                                          int n1, int n2,
                                          Components<Scalar>& components, int pos) {
    for (int j = 0; j < n1; j++) {
        for (int i = 0; i < n1; i++) {
            components[pos].insertBackUncompressed(i, j) =
                grm(rowMap[nms1[i]], columnMap[nms1[j]]);
        }
    }
    components[pos].finalize();
    pos++;

    for (int j = 0; j < n2; j++) {
        for (int i = 0; i < n2; i++) {
            components[pos].insertBackUncompressed(i + n1, j + n1) =
                grm(rowMap[nms2[i]], columnMap[nms2[j]]);
        }
    }
    components[pos].finalize();
    pos++;

    for (int j = 0; j < n1; j++) {
        for (int i = 0; i < n2; i++) {
            components[pos].insertBackUncompressed(i + n1, j) =
                grm(rowMap[nms2[i]], columnMap[nms1[j]]);
        }
    }
    for (int j = 0; j < n2; j++) {
        for (int i = 0; i < n1; i++) {
            components[pos].insertBackUncompressed(i, j + n1) =
                grm(rowMap[nms1[i]], columnMap[nms2[j]]);
        }
    }
    components[pos].finalize();
}

template <typename Scalar>
void BivariateREML::fillResidualComponents(const std::vector<int>& nms1,
                                           const std::vector<int>& nms2,
                                           int n1, int n2, bool ignoreCe,
                                           Components<Scalar>& components, int pos) {
    for (int i = 0; i < n1; i++) {
        components[pos].insertBackUncompressed(i, i) = static_cast<Scalar>(1.0);
    }
    components[pos].finalize();
    pos++;

    for (int i = 0; i < n2; i++) {
        components[pos].insertBackUncompressed(i + n1, i + n1) =
            static_cast<Scalar>(1.0);
    }
    components[pos].finalize();
    pos++;

    if (ignoreCe) return;

    for (int j = 0; j < n1; j++) {
        for (int i = 0; i < n2; i++) {
            if (nms2[i] == nms1[j]) {
                components[pos].insertBackUncompressed(i + n1, j) =
                    static_cast<Scalar>(1.0);
            }
        }
    }
    for (int j = 0; j < n2; j++) {
        for (int i = 0; i < n1; i++) {
            if (nms1[i] == nms2[j]) {
                components[pos].insertBackUncompressed(i, j + n1) =
                    static_cast<Scalar>(1.0);
            }
        }
    }
}

template <typename Scalar>
BivariateREML::Matrix<Scalar> BivariateREML::stackDesign(
    const Matrix<Scalar>& design, const std::vector<int>& nms1,
    const std::vector<int>& nms2, int n1, int n2) {
    const auto columns = static_cast<int>(design.cols());
    Matrix<Scalar> stacked = Matrix<Scalar>::Zero(n1 + n2, 2 * columns);
    for (int i = 0; i < n1; i++) {
        stacked.row(i).head(columns) = design.row(nms1[i]);
    }
    for (int i = 0; i < n2; i++) {
        stacked.row(n1 + i).tail(columns) = design.row(nms2[i]);
    }
    return stacked;
}

template <typename Scalar>
void BivariateREML::updateFixedCorrelationComponents(
    const Vector<Scalar>& previousVariance,
    const CorrelationLayout& reducedLayout,
    const CorrelationLayout& originalLayout,
    const std::vector<double>& fixedCorrelationValues,
    const Components<Scalar>& originalComponents,
    Components<Scalar>& updatedComponents) {
    for (int i = 0; i < static_cast<int>(fixedCorrelationValues.size()); i++) {
        const double g1 = previousVariance[reducedLayout.trait1[i]];
        const double g2 = previousVariance[reducedLayout.trait2[i]];
        const int trait1 = originalLayout.trait1[i];
        const int trait2 = originalLayout.trait2[i];
        const int covariance = originalLayout.covariance[i];
        updatedComponents[trait1] = originalComponents[trait1] +
                                    originalComponents[covariance] *
                                        (0.5 * fixedCorrelationValues[i] * std::sqrt(g2 / g1));
        updatedComponents[trait2] = originalComponents[trait2] +
                                    originalComponents[covariance] *
                                        (0.5 * fixedCorrelationValues[i] * std::sqrt(g1 / g2));
    }
}

template <typename Scalar>
bool BivariateREML::invertV(const Components<Scalar>& sparseComponents,
                            const std::vector<int>& componentIndices, int sampleCount,
                            const Vector<Scalar>& previousVariance,
                            Matrix<Scalar>& inverse, double& logdet, int& method) {
    logdet = 0.0;
    inverse = Matrix<Scalar>::Zero(sampleCount, sampleCount);

    for (int i = 0; i < static_cast<int>(componentIndices.size()); i++) {
        double cur_varcmp = previousVariance[i];
        #pragma omp parallel for
        for (int k = 0; k < sparseComponents[componentIndices[i]].outerSize(); ++k) {
            for (typename Sparse<Scalar>::InnerIterator it(sparseComponents[componentIndices[i]], k); it; ++it) {
                inverse(it.row(), it.col()) += it.value() * cur_varcmp;
            }
        }
    }

    if (method == 0) {
        if (!computInverseLogdetLDLT(inverse, logdet)) {
            method = 1;
        }
    }
    if (method == 1) {
        if (!computInverseLogdetLU(inverse, logdet)) LOGGER.e(0, "the variance-covariance matrix V is not invertible.");
    }
    return true;
}

template bool BivariateREML::invertV<float>(const Components<float>&,
                                            const std::vector<int>&, int, const Vector<float>&, Matrix<float>&, double&, int&);
template bool BivariateREML::invertV<double>(const Components<double>&,
                                             const std::vector<int>&, int, const Vector<double>&, Matrix<double>&, double&, int&);

template void BivariateREML::fillGeneticComponents<float>(
    const Matrix<float>&, const std::vector<int>&, const std::vector<int>&,
    const std::vector<int>&, const std::vector<int>&, int, int,
    Components<float>&, int);
template void BivariateREML::fillGeneticComponents<double>(
    const Matrix<double>&, const std::vector<int>&, const std::vector<int>&,
    const std::vector<int>&, const std::vector<int>&, int, int,
    Components<double>&, int);

template void BivariateREML::fillResidualComponents<float>(
    const std::vector<int>&, const std::vector<int>&, int, int, bool,
    Components<float>&, int);
template void BivariateREML::fillResidualComponents<double>(
    const std::vector<int>&, const std::vector<int>&, int, int, bool,
    Components<double>&, int);

template void BivariateREML::reserveComponents<float>(Components<float>&,
                                                      const ComponentPlan&);
template void BivariateREML::reserveComponents<double>(Components<double>&,
                                                       const ComponentPlan&);

template BivariateREML::Matrix<float> BivariateREML::stackDesign<float>(
    const Matrix<float>&, const std::vector<int>&, const std::vector<int>&,
    int, int);
template BivariateREML::Matrix<double> BivariateREML::stackDesign<double>(
    const Matrix<double>&, const std::vector<int>&, const std::vector<int>&,
    int, int);

template void BivariateREML::updateFixedCorrelationComponents<float>(
    const Vector<float>&, const CorrelationLayout&, const CorrelationLayout&,
    const std::vector<double>&, const Components<float>&,
    Components<float>&);
template void BivariateREML::updateFixedCorrelationComponents<double>(
    const Vector<double>&, const CorrelationLayout&, const CorrelationLayout&,
    const std::vector<double>&, const Components<double>&,
    Components<double>&);

template void BivariateREML::constrainCorrelation<float>(Vector<float>&,
                                                         const CorrelationLayout&, bool, double);
template void BivariateREML::constrainCorrelation<double>(Vector<double>&,
                                                          const CorrelationLayout&, bool, double);

template void BivariateREML::calculateCorrelation<float>(const Vector<float>&,
                                                         const Matrix<float>&, const CorrelationLayout&, Vector<float>&,
                                                         Vector<float>&, std::vector<std::string>&);
template void BivariateREML::calculateCorrelation<double>(const Vector<double>&,
                                                          const Matrix<double>&, const CorrelationLayout&, Vector<double>&,
                                                          Vector<double>&, std::vector<std::string>&);
