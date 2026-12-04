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

void mlma::write_association_header(std::ostream& out) {
    out << "Chr\tSNP\tbp\tA1\tA2\tFreq\tb\tse\tp" << std::endl;
}

void mlma::write_association_row(std::ostream& out, const AssociationRecord& record) {
    out << record.chr_ << "\t" << record.snp_ << "\t" << record.bp_ << "\t" << record.a1_ << "\t" << record.a2_ << "\t";
    if (record.pval_ > 1.5) out << "NA\tNA\tNA\tNA" << std::endl;
    else out << record.freq_ << "\t" << record.beta_ << "\t" << record.se_ << "\t" << record.pval_ << std::endl;
}

mlma::LocoChromosomes mlma::loco_chromosomes(const std::vector<int>& marker_chromosomes, int autosome_num) {
    LocoChromosomes result;
    result.unique_ = marker_chromosomes;
    std::stable_sort(result.unique_.begin(), result.unique_.end());
    result.unique_.erase(std::unique(result.unique_.begin(), result.unique_.end()), result.unique_.end());
    for (std::size_t i = 0; i < result.unique_.size(); i++) {
        if (result.unique_[i] <= autosome_num) result.autosomes_.push_back(result.unique_[i]);
    }
    return result;
}

bool mlma::invert_flat_lu(int dimension, float* matrix, double& logdet) {
    auto* inverse_variance_buffer = new double[dimension * dimension];
    const uint64_t num_dimensions = static_cast<uint64_t>(dimension);

    #pragma omp parallel for
    for (uint64_t i = 0; i < num_dimensions; i++) {
        for (uint64_t j = 0; j < num_dimensions; j++) {
            inverse_variance_buffer[i * dimension + j] = matrix[i * dimension + j];
        }
    }

    int lapack_dimension = (int)dimension;
    auto* ipiv = new int[dimension + 1];
    int lwork = lapack_dimension * lapack_dimension;
    auto* work = new double[dimension * dimension];
    int info;
#if GCTA_CPU_x86
    dgetrf(&lapack_dimension, &lapack_dimension, inverse_variance_buffer, &lapack_dimension, ipiv, &info);
#else
    dgetrf_(&lapack_dimension, &lapack_dimension, inverse_variance_buffer, &lapack_dimension, ipiv, &info);
#endif
    if (info < 0) LOGGER.e(0, "LU decomposition failed. Invalid values found in the matrix.\n");
    else if (info > 0) {
        // free memory
        delete[] inverse_variance_buffer;
        delete[] ipiv;
        delete[] work;

        return (false);
    } else {
        logdet = 0.0;
        for (uint64_t i = 0; i < num_dimensions; i++) {
            double diagonal_value = inverse_variance_buffer[i * dimension + i];
            logdet += log(fabs(diagonal_value));
        }

        // Calcualte V inverse
#if GCTA_CPU_x86
        dgetri(&lapack_dimension, inverse_variance_buffer, &lapack_dimension, ipiv, work, &lwork, &info);
#else
        dgetri_(&lapack_dimension, inverse_variance_buffer, &lapack_dimension, ipiv, work, &lwork, &info);
#endif
        if (info < 0) LOGGER.e(0, "invalid values found in the variance-covariance (V) matrix.\n");
        else if (info > 0) {
            // free memory
            delete[] inverse_variance_buffer;
            delete[] ipiv;
            delete[] work;
            return (false);
        } else {
            #pragma omp parallel for
            for (uint64_t j = 0; j < num_dimensions; j++) {
                for (uint64_t i = 0; i < num_dimensions; i++) matrix[i * dimension + j] = inverse_variance_buffer[i * dimension + j];
            }
        }
    }

    // free memory
    delete[] inverse_variance_buffer;
    delete[] ipiv;
    delete[] work;

    return true;
}

template <typename Scalar>
std::vector<float> mlma::association_phenotype(const Vector<Scalar>& phenotypes, const Matrix<Scalar>& covariates,
                                               const Vector<Scalar>& coefficients, bool no_adj_covar) {
    Vector<Scalar> adjusted = phenotypes;
    if (!no_adj_covar) adjusted = phenotypes.array() - (covariates * coefficients).array(); // adjust phenotype for covariates
    std::vector<float> result(adjusted.size());
    for (std::size_t i = 0; i < result.size(); i++) result[i] = adjusted[i];
    return result;
}

template <typename Scalar>
mlma::Matrix<Scalar> mlma::make_loco_grm(unsigned long target_chromosome, const std::vector<int>& chrs,
                                         const std::vector<float*>& grm_chrs, const std::vector<float>& marker_count,
                                         const std::vector<int>& kp, unsigned long num_indi) {
    unsigned long i = 0, j = 0, c2 = 0;
    Matrix<Scalar> result = Matrix<Scalar>::Zero(num_indi, num_indi);
    double total_marker_count = 0;
    for (c2 = 0; c2 < chrs.size(); c2++) {
        if (chrs[target_chromosome] == chrs[c2]) continue;
        #pragma omp parallel for private(j)
        for (i = 0; i < num_indi; i++) {
            for (j = 0; j <= i; j++) {
                result(i, j) += (grm_chrs[c2])[kp[i] * num_indi + kp[j]] * marker_count[c2];
            }
        }
        total_marker_count += marker_count[c2];
    }

    #pragma omp parallel for private(j)
    for (i = 0; i < num_indi; i++) {
        for (j = 0; j <= i; j++) {
            result(i, j) /= total_marker_count;
            result(j, i) = result(i, j);
        }
    }
    return result;
}

template <typename Scalar>
mlma::Matrix<Scalar> mlma::copy_flat_grm(const float* source, unsigned long num_indi, const std::vector<int>& kp) {
    unsigned long i = 0, j = 0;
    Matrix<Scalar> result(num_indi, num_indi);
    #pragma omp parallel for private(j)
    for (i = 0; i < num_indi; i++) {
        for (j = 0; j <= i; j++) {
            result(j, i) = result(i, j) = source[kp[i] * num_indi + kp[j]];
        }
    }
    return result;
}

template <typename Scalar>
mlma::AlignedGrm<Scalar> mlma::align_grm(const Matrix<Scalar>& source, const Eigen::MatrixXf& source_n,
                                         const std::vector<int>& kp) {
    const unsigned long num_indi = kp.size();
    unsigned long j = 0, k = 0;
    AlignedGrm<Scalar> result;
    result.values_.resize(num_indi, num_indi);
    result.counts_.resize(num_indi, num_indi);
    #pragma omp parallel for private(k)
    for (j = 0; j < num_indi; j++) {
        for (k = 0; k <= j; k++) {
            if (kp[j] >= kp[k]) {
                result.values_(k, j) = result.values_(j, k) = source(kp[j], kp[k]);
                result.counts_(k, j) = result.counts_(j, k) = source_n(kp[j], kp[k]);
            } else {
                result.values_(k, j) = result.values_(j, k) = source(kp[k], kp[j]);
                result.counts_(k, j) = result.counts_(j, k) = source_n(kp[k], kp[j]);
            }
        }
    }
    return result;
}

template <typename Scalar>
void mlma::subtract_grm(Matrix<Scalar>& base, const Eigen::MatrixXf& base_n,
                        const Matrix<Scalar>& subtract, const Eigen::MatrixXf& subtract_n, const std::vector<int>& kp) {
    const unsigned long num_indi = base.rows();
    unsigned long j = 0, k = 0;
    #pragma omp parallel for private(k)
    for (j = 0; j < num_indi; j++) {
        for (k = 0; k <= j; k++) {
            if (kp[j] >= kp[k]) base(k, j) = base(j, k) = (base(j, k) * base_n(j, k) - subtract(kp[j], kp[k]) * subtract_n(kp[j], kp[k])) / (base_n(j, k) - subtract_n(kp[j], kp[k]));
            else base(k, j) = base(j, k) = (base(j, k) * base_n(j, k) - subtract(kp[k], kp[j]) * subtract_n(kp[k], kp[j])) / (base_n(j, k) - subtract_n(kp[k], kp[j]));
        }
    }
}

template <typename Scalar>
mlma::Result<Scalar> mlma::run(const Input<Scalar>& input) {
    const int max_block_size = 10000;
    const unsigned long num_indi = input.sample_count_;
    const unsigned long num_marker = input.marker_count_;
    double covariate_information = 0.0;
    double chisq = 0.0;
    auto* genotypes = new float[num_indi];
    auto* inverse_variance_design = new float[num_indi];
    auto* inverse_variance = new float[num_indi * num_indi];
    #pragma omp parallel for
    for (unsigned long i = 0; i < num_indi; i++) {
        for (unsigned long j = 0; j < num_indi; j++) inverse_variance[i * num_indi + j] = input.inverse_variance_(i, j);
    }
    input.inverse_variance_.resize(0, 0);

    Result<Scalar> result;
    result.beta_.resize(num_marker);
    result.se_ = Vector<Scalar>::Zero(num_marker);
    result.pval_ = Vector<Scalar>::Constant(num_marker, 2.0);
    LOGGER << "\nRunning association tests for " << num_marker << " SNPs ..." << std::endl;
    int new_start = 0;
    int block_size = 0;
    int block_column = 0;
    Eigen::MatrixXf block;
    std::vector<int> indices;
    for (unsigned long i = 0; i < num_marker; i++, block_column++) {
        if (i == static_cast<unsigned long>(new_start)) {
            block_column = 0;
            new_start = i + max_block_size;
            block_size = max_block_size;
            if (new_start > static_cast<int>(num_marker)) block_size = num_marker - i;
            indices.resize(block_size);
            for (int k = i, offset = 0; offset < block_size; k++, offset++) indices[offset] = k;
            block = input.read_block_(i, block_size);
        }

        for (unsigned long j = 0; j < num_indi; j++) genotypes[j] = block(j, block_column);
        cblas_sgemv(CblasRowMajor, CblasNoTrans, num_indi, num_indi, 1.0, inverse_variance, num_indi, genotypes, 1, 0.0, inverse_variance_design, 1);
        covariate_information = cblas_sdot(num_indi, genotypes, 1, inverse_variance_design, 1);
        result.se_[i] = 1.0 / covariate_information;
        result.beta_[i] = result.se_[i] * cblas_sdot(num_indi, input.phenotype_, 1, inverse_variance_design, 1);
        if (result.se_[i] > 1.0e-30) {
            result.se_[i] = std::sqrt(result.se_[i]);
            chisq = result.beta_[i] / result.se_[i];
            result.pval_[i] = distributions::chi_square_upper_sentinel(chisq * chisq, 1);
        }
    }
    delete[] genotypes;
    delete[] inverse_variance_design;
    delete[] inverse_variance;
    return result;
}

template <typename Scalar>
mlma::Result<Scalar> mlma::run_with_covariates(const CovariateInput<Scalar>& input) {
    const int max_block_size = 10000;
    const unsigned long num_indi = input.sample_count_;
    const unsigned long num_marker = input.marker_count_;
    const unsigned long column_count = input.covariate_count_ + 1;
    double chisq = 0.0;
    double logdet = 0.0;
    auto* inverse_variance = new float[num_indi * num_indi];
    auto* genotypes = new float[num_indi * column_count];
    auto* inverse_variance_design = new float[num_indi * column_count];
    auto* covariate_information = new float[column_count * column_count];
    auto* covariate_score = new float[column_count];
    auto* coefficients = new float[column_count];
    #pragma omp parallel for
    for (unsigned long i = 0; i < num_indi; i++) {
        for (unsigned long j = 0; j < num_indi; j++) inverse_variance[i * num_indi + j] = input.inverse_variance_(i, j);
    }
    input.inverse_variance_.resize(0, 0);
    for (unsigned long i = 0; i < num_indi; i++) {
        for (int j = 0; j < input.covariate_count_; j++) genotypes[i * column_count + j] = input.fixed_effects_(i, j);
        genotypes[i * column_count + input.covariate_count_] = 0.0;
    }

    Result<Scalar> result;
    result.beta_.resize(num_marker);
    result.se_ = Vector<Scalar>::Zero(num_marker);
    result.pval_ = Vector<Scalar>::Constant(num_marker, 2.0);
    LOGGER << "\nRunning association tests for " << num_marker << " SNPs ..." << std::endl;
    int new_start = 0;
    int block_size = 0;
    int block_column = 0;
    Eigen::MatrixXf block;
    std::vector<int> indices;
    for (unsigned long i = 0; i < num_marker; i++, block_column++) {
        if (i == static_cast<unsigned long>(new_start)) {
            block_column = 0;
            new_start = i + max_block_size;
            block_size = max_block_size;
            if (new_start > static_cast<int>(num_marker)) block_size = num_marker - i;
            indices.resize(block_size);
            for (int k = i, offset = 0; offset < block_size; k++, offset++) indices[offset] = k;
            block = input.read_block_(i, block_size);
        }

        for (unsigned long j = 0; j < num_indi; j++) genotypes[j * column_count + input.covariate_count_] = block(j, block_column);
        cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, num_indi, column_count, num_indi, 1.0, inverse_variance, num_indi, genotypes, column_count, 0.0, inverse_variance_design, column_count);
        cblas_sgemm(CblasRowMajor, CblasTrans, CblasNoTrans, column_count, column_count, num_indi, 1.0, genotypes, column_count, inverse_variance_design, column_count, 0.0, covariate_information, column_count);
        if (!input.invert_(column_count, covariate_information)) LOGGER.e(0, "Xt_Vi_X is not invertible.");
        cblas_sgemv(CblasRowMajor, CblasTrans, num_indi, column_count, 1.0, inverse_variance_design, column_count, input.phenotype_, 1, 0.0, covariate_score, 1);
        cblas_sgemv(CblasRowMajor, CblasNoTrans, column_count, column_count, 1.0, covariate_information, column_count, covariate_score, 1, 0.0, coefficients, 1);
        result.se_[i] = covariate_information[input.covariate_count_ * column_count + input.covariate_count_];
        result.beta_[i] = coefficients[input.covariate_count_];
        if (result.se_[i] > 1.0e-30) {
            result.se_[i] = std::sqrt(result.se_[i]);
            chisq = result.beta_[i] / result.se_[i];
            result.pval_[i] = distributions::chi_square_upper_sentinel(chisq * chisq, 1);
        }
    }
    delete[] inverse_variance;
    delete[] genotypes;
    delete[] inverse_variance_design;
    delete[] covariate_information;
    delete[] covariate_score;
    delete[] coefficients;
    return result;
}

template std::vector<float> mlma::association_phenotype<float>(const Vector<float>&,
                                                               const Matrix<float>&, const Vector<float>&, bool);
template std::vector<float> mlma::association_phenotype<double>(const Vector<double>&,
                                                                const Matrix<double>&, const Vector<double>&, bool);
template mlma::Matrix<float> mlma::make_loco_grm<float>(unsigned long, const std::vector<int>&,
                                                        const std::vector<float*>&, const std::vector<float>&, const std::vector<int>&, unsigned long);
template mlma::Matrix<double> mlma::make_loco_grm<double>(unsigned long, const std::vector<int>&,
                                                          const std::vector<float*>&, const std::vector<float>&, const std::vector<int>&, unsigned long);
template mlma::Matrix<float> mlma::copy_flat_grm<float>(const float*, unsigned long, const std::vector<int>&);
template mlma::Matrix<double> mlma::copy_flat_grm<double>(const float*, unsigned long, const std::vector<int>&);
template mlma::AlignedGrm<float> mlma::align_grm<float>(const Matrix<float>&, const Eigen::MatrixXf&,
                                                        const std::vector<int>&);
template mlma::AlignedGrm<double> mlma::align_grm<double>(const Matrix<double>&, const Eigen::MatrixXf&,
                                                          const std::vector<int>&);
template void mlma::subtract_grm<float>(Matrix<float>&, const Eigen::MatrixXf&,
                                        const Matrix<float>&, const Eigen::MatrixXf&, const std::vector<int>&);
template void mlma::subtract_grm<double>(Matrix<double>&, const Eigen::MatrixXf&,
                                         const Matrix<double>&, const Eigen::MatrixXf&, const std::vector<int>&);
template mlma::Result<float> mlma::run<float>(const Input<float>&);
template mlma::Result<double> mlma::run<double>(const Input<double>&);
template mlma::Result<float> mlma::run_with_covariates<float>(const CovariateInput<float>&);
template mlma::Result<double> mlma::run_with_covariates<double>(const CovariateInput<double>&);
