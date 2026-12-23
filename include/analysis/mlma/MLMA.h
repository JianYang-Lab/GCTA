#pragma once

#include "linalg/ExecutionContext.hpp"

#include <Eigen/Dense>

#include <functional>
#include <iosfwd>
#include <string>
#include <vector>

namespace mlma {
struct AssociationRecord {
    int chr_;
    std::string snp_;
    int bp_;
    std::string a1_;
    std::string a2_;
    double freq_;
    double beta_;
    double se_;
    double pval_;
};

void write_association_header(std::ostream& out);
void write_association_row(std::ostream& out, const AssociationRecord& record);

struct LocoChromosomes {
    std::vector<int> unique_;
    std::vector<int> autosomes_;
};

LocoChromosomes loco_chromosomes(const std::vector<int>& marker_chromosomes, int autosome_num);

template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

template <typename Scalar>
std::vector<float> association_phenotype(const Vector<Scalar>& phenotypes, const Matrix<Scalar>& covariates,
                                         const Vector<Scalar>& coefficients, bool no_adj_covar);

template <typename Scalar>
struct AlignedGrm {
    Matrix<Scalar> values_;
    Eigen::MatrixXf counts_;
};
using BlockReader = std::function<Eigen::MatrixXf(int, int)>;
using Inverse = std::function<bool(int, float*)>;

bool invert_flat_lu(int dimension, float* matrix, double& logdet);

template <typename Scalar>
Matrix<Scalar> make_loco_grm(unsigned long target_chromosome, const std::vector<int>& chrs,
                             const std::vector<float*>& grm_chrs, const std::vector<float>& marker_count,
                             const std::vector<int>& kp, unsigned long num_indi);

template <typename Scalar>
Matrix<Scalar> copy_flat_grm(const float* source, unsigned long num_indi, const std::vector<int>& kp);

template <typename Scalar>
AlignedGrm<Scalar> align_grm(const Matrix<Scalar>& source, const Eigen::MatrixXf& source_n,
                             const std::vector<int>& kp);

template <typename Scalar>
void subtract_grm(Matrix<Scalar>& base, const Eigen::MatrixXf& base_n,
                  const Matrix<Scalar>& subtract, const Eigen::MatrixXf& subtract_n, const std::vector<int>& kp);

template <typename Scalar>
struct Input {
    const float* phenotype_;
    Matrix<Scalar>& inverse_variance_;
    int sample_count_;
    int marker_count_;
    const BlockReader& read_block_;
    gcta_linalg::ExecutionContext execution_context_ = {};
};

template <typename Scalar>
struct CovariateInput {
    const float* phenotype_;
    Matrix<Scalar>& inverse_variance_;
    Matrix<Scalar>& fixed_effects_;
    int covariate_count_;
    int sample_count_;
    int marker_count_;
    const BlockReader& read_block_;
    const Inverse& invert_;
    gcta_linalg::ExecutionContext execution_context_ = {};
};

template <typename Scalar>
struct Result {
    Vector<Scalar> beta_;
    Vector<Scalar> se_;
    Vector<Scalar> pval_;
};

template <typename Scalar>
Result<Scalar> run(const Input<Scalar>& input);
template <typename Scalar>
Result<Scalar> run_with_covariates(const CovariateInput<Scalar>& input);

// Batched association scan through the backend of the execution context: one
// GEMM per sub-batch. run and run_with_covariates select it for a non-CPU
// backend; with a CPU context it executes the same arithmetic on the CPU.
template <typename Scalar>
Result<Scalar> run_batched(const Input<Scalar>& input);
template <typename Scalar>
Result<Scalar> run_with_covariates_batched(const CovariateInput<Scalar>& input);

extern template std::vector<float> association_phenotype<float>(const Vector<float>&,
                                                                const Matrix<float>&, const Vector<float>&, bool);
extern template std::vector<float> association_phenotype<double>(const Vector<double>&,
                                                                 const Matrix<double>&, const Vector<double>&, bool);
extern template Matrix<float> make_loco_grm<float>(unsigned long, const std::vector<int>&,
                                                   const std::vector<float*>&, const std::vector<float>&, const std::vector<int>&, unsigned long);
extern template Matrix<double> make_loco_grm<double>(unsigned long, const std::vector<int>&,
                                                     const std::vector<float*>&, const std::vector<float>&, const std::vector<int>&, unsigned long);
extern template Matrix<float> copy_flat_grm<float>(const float*, unsigned long, const std::vector<int>&);
extern template Matrix<double> copy_flat_grm<double>(const float*, unsigned long, const std::vector<int>&);
extern template AlignedGrm<float> align_grm<float>(const Matrix<float>&, const Eigen::MatrixXf&,
                                                   const std::vector<int>&);
extern template AlignedGrm<double> align_grm<double>(const Matrix<double>&, const Eigen::MatrixXf&,
                                                     const std::vector<int>&);
extern template void subtract_grm<float>(Matrix<float>&, const Eigen::MatrixXf&,
                                         const Matrix<float>&, const Eigen::MatrixXf&, const std::vector<int>&);
extern template void subtract_grm<double>(Matrix<double>&, const Eigen::MatrixXf&,
                                          const Matrix<double>&, const Eigen::MatrixXf&, const std::vector<int>&);
extern template Result<float> run<float>(const Input<float>&);
extern template Result<double> run<double>(const Input<double>&);
extern template Result<float> run_with_covariates<float>(const CovariateInput<float>&);
extern template Result<double> run_with_covariates<double>(const CovariateInput<double>&);
extern template Result<float> run_batched<float>(const Input<float>&);
extern template Result<double> run_batched<double>(const Input<double>&);
extern template Result<float> run_with_covariates_batched<float>(const CovariateInput<float>&);
extern template Result<double> run_with_covariates_batched<double>(const CovariateInput<double>&);
} // namespace mlma
