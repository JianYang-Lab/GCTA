#include "infra/cpu.h"

#include "analysis/MLMA.h"

#include "analysis/Distributions.h"
#include "analysis/GRMAlignment.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

void MLMA::writeAssociationHeader(std::ostream &out) {
    out << "Chr\tSNP\tbp\tA1\tA2\tFreq\tb\tse\tp" << std::endl;
}

void MLMA::writeAssociationRow(std::ostream &out, const AssociationRecord &record) {
    out << record.chr << "\t" << record.SNP << "\t" << record.bp << "\t" << record.A1 << "\t" << record.A2 << "\t";
    if(record.p > 1.5) out << "NA\tNA\tNA\tNA" << std::endl;
    else out << record.freq << "\t" << record.b << "\t" << record.se << "\t" << record.p << std::endl;
}

MLMA::LocoChromosomes MLMA::locoChromosomes(const std::vector<int> &markerChromosomes, int autosomeNum) {
    LocoChromosomes result;
    result.unique = markerChromosomes;
    std::stable_sort(result.unique.begin(), result.unique.end());
    result.unique.erase(std::unique(result.unique.begin(), result.unique.end()), result.unique.end());
    for(std::size_t i = 0; i < result.unique.size(); i++) {
        if(result.unique[i] <= autosomeNum) result.autosomes.push_back(result.unique[i]);
    }
    return result;
}

MLMA::SampleMap MLMA::sampleMap(const std::vector<std::string> &familyIds,
    const std::vector<std::string> &individualIds, const std::vector<int> &keep)
{
    SampleMap result;
    for(std::size_t i = 0; i < keep.size(); i++) {
        const std::string id = familyIds[keep[i]] + ":" + individualIds[keep[i]];
        result.ids.push_back(id);
        result.indices.insert({id, static_cast<int>(i)});
    }
    return result;
}

MLMA::VarianceNames MLMA::varianceNames(int grmCount) {
    VarianceNames result;
    for(int i = 0; i < grmCount; i++) {
        std::ostringstream suffix;
        if(grmCount != 1) suffix << i + 1;
        result.variance.push_back("V(G" + suffix.str() + ")");
        result.heritability.push_back("V(G" + suffix.str() + ")/Vp");
    }
    result.variance.push_back("V(e)");
    return result;
}

bool MLMA::invertFlatLU(int n, float *matrix, double &logdet) {
    double* Vi_mkl = new double[n * n];

    #pragma omp parallel for
    for (uint64_t i = 0; i < n; i++) {
        for (uint64_t j = 0; j < n; j++) {
            Vi_mkl[i * n + j] = matrix[i * n + j];
        }
    }

    int N = (int) n;
    int *IPIV = new int[n + 1];
    int LWORK = N*N;
    double *WORK = new double[n * n];
    int INFO;
#if GCTA_CPU_x86
    dgetrf(&N, &N, Vi_mkl, &N, IPIV, &INFO);
#else
    dgetrf_(&N, &N, Vi_mkl, &N, IPIV, &INFO);
#endif
    if (INFO < 0) LOGGER.e(0, "LU decomposition failed. Invalid values found in the matrix.\n");
    else if (INFO > 0) {
        // free memory
        delete[] Vi_mkl;
        delete[] IPIV;
        delete[] WORK;

        return (false);
    }else {
        logdet = 0.0;
        for (uint64_t i = 0; i < n; i++) {
            double d_buf = Vi_mkl[i * n + i];
            logdet += log(fabs(d_buf));
        }

        // Calcualte V inverse
#if GCTA_CPU_x86
        dgetri(&N, Vi_mkl, &N, IPIV, WORK, &LWORK, &INFO);
#else
        dgetri_(&N, Vi_mkl, &N, IPIV, WORK, &LWORK, &INFO);
#endif
        if (INFO < 0) LOGGER.e(0, "invalid values found in the variance-covariance (V) matrix.\n");
        else if (INFO > 0) {
            // free memory
            delete[] Vi_mkl;
            delete[] IPIV;
            delete[] WORK;
            return (false);
        }else {
            #pragma omp parallel for
            for (uint64_t j = 0; j < n; j++) {
                for (uint64_t i = 0; i < n; i++) matrix[i * n + j] = Vi_mkl[i * n + j];
            }
        }
    }

    // free memory
    delete[] Vi_mkl;
    delete[] IPIV;
    delete[] WORK;

    return true;
}

template<typename Scalar>
MLMA::Vector<Scalar> MLMA::phenotype(const std::vector<std::string> &phenotypeIds,
    const std::vector<std::vector<std::string>> &values, int mphen,
    const std::map<std::string, int> &sampleIndices, int sampleCount)
{
    Vector<Scalar> result = Vector<Scalar>::Zero(sampleCount);
    for(std::size_t i = 0; i < phenotypeIds.size(); i++) {
        const std::map<std::string, int>::const_iterator iter = sampleIndices.find(phenotypeIds[i]);
        if(iter == sampleIndices.end()) continue;
        result[iter->second] = std::atof(values[i][mphen - 1].c_str());
    }
    return result;
}

template<typename Scalar>
std::vector<float> MLMA::associationPhenotype(const Vector<Scalar> &y, const Matrix<Scalar> &X,
    const Vector<Scalar> &coefficients, bool noAdjCovar)
{
    Vector<Scalar> adjusted = y;
    if(!noAdjCovar) adjusted = y.array() - (X * coefficients).array(); // adjust phenotype for covariates
    std::vector<float> result(adjusted.size());
    for(std::size_t i = 0; i < result.size(); i++) result[i] = adjusted[i];
    return result;
}

template<typename Scalar>
MLMA::Matrix<Scalar> MLMA::makeLocoGrm(unsigned long targetChromosome, const std::vector<int> &chrs,
    const std::vector<float *> &grmChrs, const std::vector<float> &markerCount,
    const std::vector<int> &kp, unsigned long n)
{
    unsigned long i = 0, j = 0, c2 = 0;
    Matrix<Scalar> result = Matrix<Scalar>::Zero(n, n);
    double dBuf = 0;
    for(c2 = 0; c2 < chrs.size(); c2++) {
        if(chrs[targetChromosome] == chrs[c2]) continue;
        #pragma omp parallel for private(j)
        for(i = 0; i < n; i++) {
            for(j = 0; j <= i; j++) {
                result(i, j) += (grmChrs[c2])[kp[i] * n + kp[j]] * markerCount[c2];
            }
        }
        dBuf += markerCount[c2];
    }

    #pragma omp parallel for private(j)
    for(i = 0; i < n; i++) {
        for(j = 0; j <= i; j++) {
            result(i, j) /= dBuf;
            result(j, i) = result(i, j);
        }
    }
    return result;
}

template<typename Scalar>
MLMA::Matrix<Scalar> MLMA::copyGrm(const Matrix<Scalar> &source, const std::vector<int> &kp)
{
    return GRMAlignment::copyMatrix<Scalar>(source, kp);
}

template<typename Scalar>
MLMA::Matrix<Scalar> MLMA::copyFlatGrm(const float *source, unsigned long n, const std::vector<int> &kp)
{
    unsigned long i = 0, j = 0;
    Matrix<Scalar> result(n, n);
    #pragma omp parallel for private(j)
    for(i = 0; i < n; i++) {
        for(j = 0; j <= i; j++) {
            result(j, i) = result(i, j) = source[kp[i] * n + kp[j]];
        }
    }
    return result;
}

template<typename Scalar>
MLMA::Matrix<Scalar> MLMA::alignGrm(const Matrix<Scalar> &source, const std::vector<int> &kp)
{
    return GRMAlignment::alignMatrix<Scalar>(source, kp);
}

template<typename Scalar>
MLMA::AlignedGrm<Scalar> MLMA::alignGrm(const Matrix<Scalar> &source, const Eigen::MatrixXf &sourceN,
    const std::vector<int> &kp)
{
    const unsigned long n = kp.size();
    unsigned long j = 0, k = 0;
    AlignedGrm<Scalar> result;
    result.values.resize(n, n);
    result.counts.resize(n, n);
    #pragma omp parallel for private(k)
    for(j = 0; j < n; j++) {
        for(k = 0; k <= j; k++) {
            if(kp[j] >= kp[k]) {
                result.values(k, j) = result.values(j, k) = source(kp[j], kp[k]);
                result.counts(k, j) = result.counts(j, k) = sourceN(kp[j], kp[k]);
            }
            else {
                result.values(k, j) = result.values(j, k) = source(kp[k], kp[j]);
                result.counts(k, j) = result.counts(j, k) = sourceN(kp[k], kp[j]);
            }
        }
    }
    return result;
}

template<typename Scalar>
void MLMA::subtractGrm(Matrix<Scalar> &base, const Eigen::MatrixXf &baseN,
    const Matrix<Scalar> &subtract, const Eigen::MatrixXf &subtractN, const std::vector<int> &kp)
{
    const unsigned long n = base.rows();
    unsigned long j = 0, k = 0;
    #pragma omp parallel for private(k)
    for(j = 0; j < n; j++) {
        for(k = 0; k <= j; k++) {
            if(kp[j] >= kp[k]) base(k, j) = base(j, k) = (base(j, k) * baseN(j, k) - subtract(kp[j], kp[k]) * subtractN(kp[j], kp[k])) / (baseN(j, k) - subtractN(kp[j], kp[k]));
            else base(k, j) = base(j, k) = (base(j, k) * baseN(j, k) - subtract(kp[k], kp[j]) * subtractN(kp[k], kp[j])) / (baseN(j, k) - subtractN(kp[k], kp[j]));
        }
    }
}

template<typename Scalar>
MLMA::Result<Scalar> MLMA::run(const Input<Scalar> &input) {
    const int maxBlockSize = 10000;
    const unsigned long n = input.sampleCount;
    const unsigned long m = input.markerCount;
    double xtViX = 0.0;
    double chisq = 0.0;
    float *x = new float[n];
    float *viX = new float[n];
    float *vi = new float[n * n];
    #pragma omp parallel for
    for(unsigned long i = 0; i < n; i++) {
        for(unsigned long j = 0; j < n; j++) vi[i * n + j] = input.inverseVariance(i, j);
    }
    input.inverseVariance.resize(0, 0);

    Result<Scalar> result;
    result.beta.resize(m);
    result.se = Vector<Scalar>::Zero(m);
    result.pval = Vector<Scalar>::Constant(m, 2.0);
    LOGGER << "\nRunning association tests for " << m << " SNPs ..." << std::endl;
    int newStart = 0;
    int blockSize = 0;
    int blockColumn = 0;
    Eigen::MatrixXf block;
    std::vector<int> indices;
    for(unsigned long i = 0; i < m; i++, blockColumn++) {
        if(i == static_cast<unsigned long>(newStart)) {
            blockColumn = 0;
            newStart = i + maxBlockSize;
            blockSize = maxBlockSize;
            if(newStart > static_cast<int>(m)) blockSize = m - i;
            indices.resize(blockSize);
            for(int k = i, l = 0; l < blockSize; k++, l++) indices[l] = k;
            block = input.readBlock(i, blockSize);
        }

        for(unsigned long j = 0; j < n; j++) x[j] = block(j, blockColumn);
        cblas_sgemv(CblasRowMajor, CblasNoTrans, n, n, 1.0, vi, n, x, 1, 0.0, viX, 1);
        xtViX = cblas_sdot(n, x, 1, viX, 1);
        result.se[i] = 1.0 / xtViX;
        result.beta[i] = result.se[i] * cblas_sdot(n, input.phenotype, 1, viX, 1);
        if(result.se[i] > 1.0e-30) {
            result.se[i] = std::sqrt(result.se[i]);
            chisq = result.beta[i] / result.se[i];
            result.pval[i] = Distributions::chiSquareUpperSentinel(chisq * chisq, 1);
        }
    }
    delete[] x;
    delete[] viX;
    delete[] vi;
    return result;
}

template<typename Scalar>
MLMA::Result<Scalar> MLMA::runWithCovariates(const CovariateInput<Scalar> &input) {
    const int maxBlockSize = 10000;
    const unsigned long n = input.sampleCount;
    const unsigned long m = input.markerCount;
    const unsigned long columnCount = input.covariateCount + 1;
    double chisq = 0.0;
    double logdet = 0.0;
    float *vi = new float[n * n];
    float *x = new float[n * columnCount];
    float *viX = new float[n * columnCount];
    float *xtViX = new float[columnCount * columnCount];
    float *xtViY = new float[columnCount];
    float *coefficients = new float[columnCount];
    #pragma omp parallel for
    for(unsigned long i = 0; i < n; i++) {
        for(unsigned long j = 0; j < n; j++) vi[i * n + j] = input.inverseVariance(i, j);
    }
    input.inverseVariance.resize(0, 0);
    for(unsigned long i = 0; i < n; i++) {
        for(int j = 0; j < input.covariateCount; j++) x[i * columnCount + j] = input.fixedEffects(i, j);
        x[i * columnCount + input.covariateCount] = 0.0;
    }

    Result<Scalar> result;
    result.beta.resize(m);
    result.se = Vector<Scalar>::Zero(m);
    result.pval = Vector<Scalar>::Constant(m, 2.0);
    LOGGER << "\nRunning association tests for " << m << " SNPs ..." << std::endl;
    int newStart = 0;
    int blockSize = 0;
    int blockColumn = 0;
    Eigen::MatrixXf block;
    std::vector<int> indices;
    for(unsigned long i = 0; i < m; i++, blockColumn++) {
        if(i == static_cast<unsigned long>(newStart)) {
            blockColumn = 0;
            newStart = i + maxBlockSize;
            blockSize = maxBlockSize;
            if(newStart > static_cast<int>(m)) blockSize = m - i;
            indices.resize(blockSize);
            for(int k = i, l = 0; l < blockSize; k++, l++) indices[l] = k;
            block = input.readBlock(i, blockSize);
        }

        for(unsigned long j = 0; j < n; j++) x[j * columnCount + input.covariateCount] = block(j, blockColumn);
        cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, columnCount, n, 1.0, vi, n, x, columnCount, 0.0, viX, columnCount);
        cblas_sgemm(CblasRowMajor, CblasTrans, CblasNoTrans, columnCount, columnCount, n, 1.0, x, columnCount, viX, columnCount, 0.0, xtViX, columnCount);
        if(!input.invert(columnCount, xtViX)) LOGGER.e(0, "Xt_Vi_X is not invertible.");
        cblas_sgemv(CblasRowMajor, CblasTrans, n, columnCount, 1.0, viX, columnCount, input.phenotype, 1, 0.0, xtViY, 1);
        cblas_sgemv(CblasRowMajor, CblasNoTrans, columnCount, columnCount, 1.0, xtViX, columnCount, xtViY, 1, 0.0, coefficients, 1);
        result.se[i] = xtViX[input.covariateCount * columnCount + input.covariateCount];
        result.beta[i] = coefficients[input.covariateCount];
        if(result.se[i] > 1.0e-30) {
            result.se[i] = std::sqrt(result.se[i]);
            chisq = result.beta[i] / result.se[i];
            result.pval[i] = Distributions::chiSquareUpperSentinel(chisq * chisq, 1);
        }
    }
    delete[] vi;
    delete[] x;
    delete[] viX;
    delete[] xtViX;
    delete[] xtViY;
    delete[] coefficients;
    return result;
}

template MLMA::Vector<float> MLMA::phenotype<float>(const std::vector<std::string> &,
    const std::vector<std::vector<std::string>> &, int, const std::map<std::string, int> &, int);
template MLMA::Vector<double> MLMA::phenotype<double>(const std::vector<std::string> &,
    const std::vector<std::vector<std::string>> &, int, const std::map<std::string, int> &, int);
template std::vector<float> MLMA::associationPhenotype<float>(const Vector<float> &,
    const Matrix<float> &, const Vector<float> &, bool);
template std::vector<float> MLMA::associationPhenotype<double>(const Vector<double> &,
    const Matrix<double> &, const Vector<double> &, bool);
template MLMA::Matrix<float> MLMA::makeLocoGrm<float>(unsigned long, const std::vector<int> &,
    const std::vector<float *> &, const std::vector<float> &, const std::vector<int> &, unsigned long);
template MLMA::Matrix<double> MLMA::makeLocoGrm<double>(unsigned long, const std::vector<int> &,
    const std::vector<float *> &, const std::vector<float> &, const std::vector<int> &, unsigned long);
template MLMA::Matrix<float> MLMA::copyGrm<float>(const Matrix<float> &, const std::vector<int> &);
template MLMA::Matrix<double> MLMA::copyGrm<double>(const Matrix<double> &, const std::vector<int> &);
template MLMA::Matrix<float> MLMA::copyFlatGrm<float>(const float *, unsigned long, const std::vector<int> &);
template MLMA::Matrix<double> MLMA::copyFlatGrm<double>(const float *, unsigned long, const std::vector<int> &);
template MLMA::Matrix<float> MLMA::alignGrm<float>(const Matrix<float> &, const std::vector<int> &);
template MLMA::Matrix<double> MLMA::alignGrm<double>(const Matrix<double> &, const std::vector<int> &);
template MLMA::AlignedGrm<float> MLMA::alignGrm<float>(const Matrix<float> &, const Eigen::MatrixXf &,
    const std::vector<int> &);
template MLMA::AlignedGrm<double> MLMA::alignGrm<double>(const Matrix<double> &, const Eigen::MatrixXf &,
    const std::vector<int> &);
template void MLMA::subtractGrm<float>(Matrix<float> &, const Eigen::MatrixXf &,
    const Matrix<float> &, const Eigen::MatrixXf &, const std::vector<int> &);
template void MLMA::subtractGrm<double>(Matrix<double> &, const Eigen::MatrixXf &,
    const Matrix<double> &, const Eigen::MatrixXf &, const std::vector<int> &);
template MLMA::Result<float> MLMA::run<float>(const Input<float> &);
template MLMA::Result<double> MLMA::run<double>(const Input<double> &);
template MLMA::Result<float> MLMA::runWithCovariates<float>(const CovariateInput<float> &);
template MLMA::Result<double> MLMA::runWithCovariates<double>(const CovariateInput<double> &);
