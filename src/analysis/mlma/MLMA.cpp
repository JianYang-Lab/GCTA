#include "infra/numeric_backend.h"

#include "analysis/mlma/MLMA.h"

#include "analysis/stat/Distributions.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <ostream>
#include <string>
#include <vector>

void MLMA::writeAssociationHeader(std::ostream& out) {
    out << "Chr\tSNP\tbp\tA1\tA2\tFreq\tb\tse\tp" << std::endl;
}

void MLMA::writeAssociationRow(std::ostream& out, const AssociationRecord& record) {
    out << record.chr << "\t" << record.SNP << "\t" << record.bp << "\t" << record.A1 << "\t" << record.A2 << "\t";
    if (record.pval > 1.5) out << "NA\tNA\tNA\tNA" << std::endl;
    else out << record.freq << "\t" << record.beta << "\t" << record.se << "\t" << record.pval << std::endl;
}

MLMA::LocoChromosomes MLMA::locoChromosomes(const std::vector<int>& markerChromosomes, int autosomeNum) {
    LocoChromosomes result;
    result.unique = markerChromosomes;
    std::stable_sort(result.unique.begin(), result.unique.end());
    result.unique.erase(std::unique(result.unique.begin(), result.unique.end()), result.unique.end());
    for (std::size_t i = 0; i < result.unique.size(); i++) {
        if (result.unique[i] <= autosomeNum) result.autosomes.push_back(result.unique[i]);
    }
    return result;
}

bool MLMA::invertFlatLU(int dimension, float* matrix, double& logdet) {
    auto* inverseVarianceBuffer = new double[dimension * dimension];
    const uint64_t numDimensions = static_cast<uint64_t>(dimension);

    #pragma omp parallel for
    for (uint64_t i = 0; i < numDimensions; i++) {
        for (uint64_t j = 0; j < numDimensions; j++) {
            inverseVarianceBuffer[i * dimension + j] = matrix[i * dimension + j];
        }
    }

    int lapackDimension = (int)dimension;
    auto* IPIV = new int[dimension + 1];
    int LWORK = lapackDimension * lapackDimension;
    auto* WORK = new double[dimension * dimension];
    int INFO;
#if GCTA_CPU_x86
    dgetrf(&lapackDimension, &lapackDimension, inverseVarianceBuffer, &lapackDimension, IPIV, &INFO);
#else
    dgetrf_(&lapackDimension, &lapackDimension, inverseVarianceBuffer, &lapackDimension, IPIV, &INFO);
#endif
    if (INFO < 0) LOGGER.e(0, "LU decomposition failed. Invalid values found in the matrix.\n");
    else if (INFO > 0) {
        // free memory
        delete[] inverseVarianceBuffer;
        delete[] IPIV;
        delete[] WORK;

        return (false);
    } else {
        logdet = 0.0;
        for (uint64_t i = 0; i < numDimensions; i++) {
            double diagonal_value = inverseVarianceBuffer[i * dimension + i];
            logdet += log(fabs(diagonal_value));
        }

        // Calcualte V inverse
#if GCTA_CPU_x86
        dgetri(&lapackDimension, inverseVarianceBuffer, &lapackDimension, IPIV, WORK, &LWORK, &INFO);
#else
        dgetri_(&lapackDimension, inverseVarianceBuffer, &lapackDimension, IPIV, WORK, &LWORK, &INFO);
#endif
        if (INFO < 0) LOGGER.e(0, "invalid values found in the variance-covariance (V) matrix.\n");
        else if (INFO > 0) {
            // free memory
            delete[] inverseVarianceBuffer;
            delete[] IPIV;
            delete[] WORK;
            return (false);
        } else {
            #pragma omp parallel for
            for (uint64_t j = 0; j < numDimensions; j++) {
                for (uint64_t i = 0; i < numDimensions; i++) matrix[i * dimension + j] = inverseVarianceBuffer[i * dimension + j];
            }
        }
    }

    // free memory
    delete[] inverseVarianceBuffer;
    delete[] IPIV;
    delete[] WORK;

    return true;
}

template <typename Scalar>
std::vector<float> MLMA::associationPhenotype(const Vector<Scalar>& phenotypes, const Matrix<Scalar>& covariates,
                                              const Vector<Scalar>& coefficients, bool noAdjCovar) {
    Vector<Scalar> adjusted = phenotypes;
    if (!noAdjCovar) adjusted = phenotypes.array() - (covariates * coefficients).array(); // adjust phenotype for covariates
    std::vector<float> result(adjusted.size());
    for (std::size_t i = 0; i < result.size(); i++) result[i] = adjusted[i];
    return result;
}

template <typename Scalar>
MLMA::Matrix<Scalar> MLMA::makeLocoGrm(unsigned long targetChromosome, const std::vector<int>& chrs,
                                       const std::vector<float*>& grmChrs, const std::vector<float>& markerCount,
                                       const std::vector<int>& kp, unsigned long numIndi) {
    unsigned long i = 0, j = 0, c2 = 0;
    Matrix<Scalar> result = Matrix<Scalar>::Zero(numIndi, numIndi);
    double totalMarkerCount = 0;
    for (c2 = 0; c2 < chrs.size(); c2++) {
        if (chrs[targetChromosome] == chrs[c2]) continue;
        #pragma omp parallel for private(j)
        for (i = 0; i < numIndi; i++) {
            for (j = 0; j <= i; j++) {
                result(i, j) += (grmChrs[c2])[kp[i] * numIndi + kp[j]] * markerCount[c2];
            }
        }
        totalMarkerCount += markerCount[c2];
    }

    #pragma omp parallel for private(j)
    for (i = 0; i < numIndi; i++) {
        for (j = 0; j <= i; j++) {
            result(i, j) /= totalMarkerCount;
            result(j, i) = result(i, j);
        }
    }
    return result;
}

template <typename Scalar>
MLMA::Matrix<Scalar> MLMA::copyFlatGrm(const float* source, unsigned long numIndi, const std::vector<int>& kp) {
    unsigned long i = 0, j = 0;
    Matrix<Scalar> result(numIndi, numIndi);
    #pragma omp parallel for private(j)
    for (i = 0; i < numIndi; i++) {
        for (j = 0; j <= i; j++) {
            result(j, i) = result(i, j) = source[kp[i] * numIndi + kp[j]];
        }
    }
    return result;
}

template <typename Scalar>
MLMA::AlignedGrm<Scalar> MLMA::alignGrm(const Matrix<Scalar>& source, const Eigen::MatrixXf& sourceN,
                                        const std::vector<int>& kp) {
    const unsigned long numIndi = kp.size();
    unsigned long j = 0, k = 0;
    AlignedGrm<Scalar> result;
    result.values.resize(numIndi, numIndi);
    result.counts.resize(numIndi, numIndi);
    #pragma omp parallel for private(k)
    for (j = 0; j < numIndi; j++) {
        for (k = 0; k <= j; k++) {
            if (kp[j] >= kp[k]) {
                result.values(k, j) = result.values(j, k) = source(kp[j], kp[k]);
                result.counts(k, j) = result.counts(j, k) = sourceN(kp[j], kp[k]);
            } else {
                result.values(k, j) = result.values(j, k) = source(kp[k], kp[j]);
                result.counts(k, j) = result.counts(j, k) = sourceN(kp[k], kp[j]);
            }
        }
    }
    return result;
}

template <typename Scalar>
void MLMA::subtractGrm(Matrix<Scalar>& base, const Eigen::MatrixXf& baseN,
                       const Matrix<Scalar>& subtract, const Eigen::MatrixXf& subtractN, const std::vector<int>& kp) {
    const unsigned long numIndi = base.rows();
    unsigned long j = 0, k = 0;
    #pragma omp parallel for private(k)
    for (j = 0; j < numIndi; j++) {
        for (k = 0; k <= j; k++) {
            if (kp[j] >= kp[k]) base(k, j) = base(j, k) = (base(j, k) * baseN(j, k) - subtract(kp[j], kp[k]) * subtractN(kp[j], kp[k])) / (baseN(j, k) - subtractN(kp[j], kp[k]));
            else base(k, j) = base(j, k) = (base(j, k) * baseN(j, k) - subtract(kp[k], kp[j]) * subtractN(kp[k], kp[j])) / (baseN(j, k) - subtractN(kp[k], kp[j]));
        }
    }
}

template <typename Scalar>
MLMA::Result<Scalar> MLMA::run(const Input<Scalar>& input) {
    const int maxBlockSize = 10000;
    const unsigned long numIndi = input.sampleCount;
    const unsigned long numMarker = input.markerCount;
    double covariateInformation = 0.0;
    double chisq = 0.0;
    auto* genotypes = new float[numIndi];
    auto* inverseVarianceDesign = new float[numIndi];
    auto* inverseVariance = new float[numIndi * numIndi];
    #pragma omp parallel for
    for (unsigned long i = 0; i < numIndi; i++) {
        for (unsigned long j = 0; j < numIndi; j++) inverseVariance[i * numIndi + j] = input.inverseVariance(i, j);
    }
    input.inverseVariance.resize(0, 0);

    Result<Scalar> result;
    result.beta.resize(numMarker);
    result.se = Vector<Scalar>::Zero(numMarker);
    result.pval = Vector<Scalar>::Constant(numMarker, 2.0);
    LOGGER << "\nRunning association tests for " << numMarker << " SNPs ..." << std::endl;
    int newStart = 0;
    int blockSize = 0;
    int blockColumn = 0;
    Eigen::MatrixXf block;
    std::vector<int> indices;
    for (unsigned long i = 0; i < numMarker; i++, blockColumn++) {
        if (i == static_cast<unsigned long>(newStart)) {
            blockColumn = 0;
            newStart = i + maxBlockSize;
            blockSize = maxBlockSize;
            if (newStart > static_cast<int>(numMarker)) blockSize = numMarker - i;
            indices.resize(blockSize);
            for (int k = i, offset = 0; offset < blockSize; k++, offset++) indices[offset] = k;
            block = input.readBlock(i, blockSize);
        }

        for (unsigned long j = 0; j < numIndi; j++) genotypes[j] = block(j, blockColumn);
        cblas_sgemv(CblasRowMajor, CblasNoTrans, numIndi, numIndi, 1.0, inverseVariance, numIndi, genotypes, 1, 0.0, inverseVarianceDesign, 1);
        covariateInformation = cblas_sdot(numIndi, genotypes, 1, inverseVarianceDesign, 1);
        result.se[i] = 1.0 / covariateInformation;
        result.beta[i] = result.se[i] * cblas_sdot(numIndi, input.phenotype, 1, inverseVarianceDesign, 1);
        if (result.se[i] > 1.0e-30) {
            result.se[i] = std::sqrt(result.se[i]);
            chisq = result.beta[i] / result.se[i];
            result.pval[i] = Distributions::chiSquareUpperSentinel(chisq * chisq, 1);
        }
    }
    delete[] genotypes;
    delete[] inverseVarianceDesign;
    delete[] inverseVariance;
    return result;
}

template <typename Scalar>
MLMA::Result<Scalar> MLMA::runWithCovariates(const CovariateInput<Scalar>& input) {
    const int maxBlockSize = 10000;
    const unsigned long numIndi = input.sampleCount;
    const unsigned long numMarker = input.markerCount;
    const unsigned long columnCount = input.covariateCount + 1;
    double chisq = 0.0;
    double logdet = 0.0;
    auto* inverseVariance = new float[numIndi * numIndi];
    auto* genotypes = new float[numIndi * columnCount];
    auto* inverseVarianceDesign = new float[numIndi * columnCount];
    auto* covariateInformation = new float[columnCount * columnCount];
    auto* covariateScore = new float[columnCount];
    auto* coefficients = new float[columnCount];
    #pragma omp parallel for
    for (unsigned long i = 0; i < numIndi; i++) {
        for (unsigned long j = 0; j < numIndi; j++) inverseVariance[i * numIndi + j] = input.inverseVariance(i, j);
    }
    input.inverseVariance.resize(0, 0);
    for (unsigned long i = 0; i < numIndi; i++) {
        for (int j = 0; j < input.covariateCount; j++) genotypes[i * columnCount + j] = input.fixedEffects(i, j);
        genotypes[i * columnCount + input.covariateCount] = 0.0;
    }

    Result<Scalar> result;
    result.beta.resize(numMarker);
    result.se = Vector<Scalar>::Zero(numMarker);
    result.pval = Vector<Scalar>::Constant(numMarker, 2.0);
    LOGGER << "\nRunning association tests for " << numMarker << " SNPs ..." << std::endl;
    int newStart = 0;
    int blockSize = 0;
    int blockColumn = 0;
    Eigen::MatrixXf block;
    std::vector<int> indices;
    for (unsigned long i = 0; i < numMarker; i++, blockColumn++) {
        if (i == static_cast<unsigned long>(newStart)) {
            blockColumn = 0;
            newStart = i + maxBlockSize;
            blockSize = maxBlockSize;
            if (newStart > static_cast<int>(numMarker)) blockSize = numMarker - i;
            indices.resize(blockSize);
            for (int k = i, offset = 0; offset < blockSize; k++, offset++) indices[offset] = k;
            block = input.readBlock(i, blockSize);
        }

        for (unsigned long j = 0; j < numIndi; j++) genotypes[j * columnCount + input.covariateCount] = block(j, blockColumn);
        cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, numIndi, columnCount, numIndi, 1.0, inverseVariance, numIndi, genotypes, columnCount, 0.0, inverseVarianceDesign, columnCount);
        cblas_sgemm(CblasRowMajor, CblasTrans, CblasNoTrans, columnCount, columnCount, numIndi, 1.0, genotypes, columnCount, inverseVarianceDesign, columnCount, 0.0, covariateInformation, columnCount);
        if (!input.invert(columnCount, covariateInformation)) LOGGER.e(0, "Xt_Vi_X is not invertible.");
        cblas_sgemv(CblasRowMajor, CblasTrans, numIndi, columnCount, 1.0, inverseVarianceDesign, columnCount, input.phenotype, 1, 0.0, covariateScore, 1);
        cblas_sgemv(CblasRowMajor, CblasNoTrans, columnCount, columnCount, 1.0, covariateInformation, columnCount, covariateScore, 1, 0.0, coefficients, 1);
        result.se[i] = covariateInformation[input.covariateCount * columnCount + input.covariateCount];
        result.beta[i] = coefficients[input.covariateCount];
        if (result.se[i] > 1.0e-30) {
            result.se[i] = std::sqrt(result.se[i]);
            chisq = result.beta[i] / result.se[i];
            result.pval[i] = Distributions::chiSquareUpperSentinel(chisq * chisq, 1);
        }
    }
    delete[] inverseVariance;
    delete[] genotypes;
    delete[] inverseVarianceDesign;
    delete[] covariateInformation;
    delete[] covariateScore;
    delete[] coefficients;
    return result;
}

template std::vector<float> MLMA::associationPhenotype<float>(const Vector<float>&,
                                                              const Matrix<float>&, const Vector<float>&, bool);
template std::vector<float> MLMA::associationPhenotype<double>(const Vector<double>&,
                                                               const Matrix<double>&, const Vector<double>&, bool);
template MLMA::Matrix<float> MLMA::makeLocoGrm<float>(unsigned long, const std::vector<int>&,
                                                      const std::vector<float*>&, const std::vector<float>&, const std::vector<int>&, unsigned long);
template MLMA::Matrix<double> MLMA::makeLocoGrm<double>(unsigned long, const std::vector<int>&,
                                                        const std::vector<float*>&, const std::vector<float>&, const std::vector<int>&, unsigned long);
template MLMA::Matrix<float> MLMA::copyFlatGrm<float>(const float*, unsigned long, const std::vector<int>&);
template MLMA::Matrix<double> MLMA::copyFlatGrm<double>(const float*, unsigned long, const std::vector<int>&);
template MLMA::AlignedGrm<float> MLMA::alignGrm<float>(const Matrix<float>&, const Eigen::MatrixXf&,
                                                       const std::vector<int>&);
template MLMA::AlignedGrm<double> MLMA::alignGrm<double>(const Matrix<double>&, const Eigen::MatrixXf&,
                                                         const std::vector<int>&);
template void MLMA::subtractGrm<float>(Matrix<float>&, const Eigen::MatrixXf&,
                                       const Matrix<float>&, const Eigen::MatrixXf&, const std::vector<int>&);
template void MLMA::subtractGrm<double>(Matrix<double>&, const Eigen::MatrixXf&,
                                        const Matrix<double>&, const Eigen::MatrixXf&, const std::vector<int>&);
template MLMA::Result<float> MLMA::run<float>(const Input<float>&);
template MLMA::Result<double> MLMA::run<double>(const Input<double>&);
template MLMA::Result<float> MLMA::runWithCovariates<float>(const CovariateInput<float>&);
template MLMA::Result<double> MLMA::runWithCovariates<double>(const CovariateInput<double>&);
