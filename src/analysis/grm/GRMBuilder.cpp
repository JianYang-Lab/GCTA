#include "infra/numeric_backend.h"

#include "analysis/grm/GRMBuilder.h"

#include "analysis/grm/DenseGRM.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include "linalg/Buffer.hpp"
#include "linalg/Gemm.h"
#include "linalg/Syrk.h"

#include <cmath>
#include <ostream>
#include <vector>

namespace {

void summarize(const Eigen::MatrixXd& matrix, int num_indi, double& diag_mean, double& diag_variance,
               double& off_mean, double& off_variance) {
    diag_mean = matrix.diagonal().mean();
    diag_variance = (matrix.diagonal() - Eigen::VectorXd::Constant(num_indi, diag_mean)).squaredNorm() / (num_indi - 1.0);
    const double off_count = 0.5 * num_indi * (num_indi - 1.0);
    off_mean = 0.0;
    for (int i = 1; i < num_indi; i++) off_mean += matrix.row(i).segment(0, i).sum();
    off_mean /= off_count;
    off_variance = 0.0;
    for (int i = 1; i < num_indi; i++) {
        off_variance += (matrix.row(i).segment(0, i) - Eigen::VectorXd::Constant(i, off_mean).transpose()).squaredNorm();
    }
    off_variance /= off_count - 1.0;
}

} // namespace

void grm_builder::build(const gcta_linalg::ExecutionContext& context, Input& input) {
    const int num_indi = input.keep_.size();
    const int num_marker = input.include_.size();
    if (!input.mlma_) {
        LOGGER << "\nCalculating the" << (input.dominance_ ? " dominance" : "")
               << " genetic relationship matrix (GRM)" << (input.x_chromosome_ ? " for the X chromosome" : "")
               << (input.dosage_ ? " using imputed dosage data" : "")
               << " ... (Note: default speed-optimized mode, may use huge RAM)" << std::endl;
    } else {
        LOGGER << "\nCalculating the genetic relationship matrix (GRM) ... " << std::endl;
    }

    std::vector<std::vector<int>> missing_positions;
    std::vector<std::vector<bool>> valid;
    if (input.have_missing_) {
        missing_positions.resize(num_indi);
        valid.resize(num_indi);
        #pragma omp parallel for
        for (int i = 0; i < num_indi; i++) {
            valid[i].resize(num_marker);
            for (int j = 0; j < num_marker; j++) {
                if (input.genotypes_(i, j) < 1e5) {
                    valid[i][j] = true;
                } else {
                    input.genotypes_(i, j) = 0.0;
                    missing_positions[i].push_back(j);
                    valid[i][j] = false;
                }
            }
        }
        input.counts_.resize(num_indi, num_indi);
        #pragma omp parallel for
        for (int i = 0; i < num_indi; i++) {
            for (int j = 0; j <= i; j++) {
                int missing = 0;
                for (int position : missing_positions[j]) {
                    missing += static_cast<int>(valid[i][position]);
                }
                input.counts_(i, j) = num_marker - missing_positions[i].size() - missing;
                input.counts_(j, i) = input.counts_(i, j);
            }
        }
    } else {
        input.counts_ = Eigen::MatrixXf::Constant(num_indi, num_indi, num_marker);
    }

    // The product follows genotypes_, not the retained-sample count: subpopulation
    // matching can shrink keep_ to empty after recoding, while the legacy Eigen
    // product (and the pinned downstream artifacts) always cover the full matrix.
    const Eigen::Index product_dim = input.genotypes_.rows();
    gcta_linalg::Buffer<float> product(product_dim, product_dim);
#ifdef GCTA_GRM_SYRK
    // Opt-in SYRK path: the symmetric update writes only the lower triangle,
    // while the full cast reads every entry, so the upper triangle must be
    // defined as zero before the cast instead of reading uninitialized
    // storage. Normalization overwrites the upper from the lower before any
    // consumer sees the matrix.
    product.view().map().setZero();
    gcta_linalg::syrk_lower(context, gcta_linalg::ConstMatrixView<float>(input.genotypes_), product.view());
#else
    // Default GEMM path: writes the full square and stays bit-pinned to the
    // legacy artifacts, so it must not gain a zero fill it never needed.
    gcta_linalg::gemm(context, gcta_linalg::ConstMatrixView<float>(input.genotypes_),
                      gcta_linalg::ConstMatrixView<float>(input.genotypes_), product.view(), gcta_linalg::Transpose::No,
                      gcta_linalg::Transpose::Yes);
#endif
    input.matrix_ = product.view().map().cast<double>();
    if (input.method_ == 1) input.counts_ = input.counts_.array() * input.marker_sd_.mean();

    #pragma omp parallel for
    for (int i = 0; i < num_indi; i++) {
        for (int j = 0; j <= i; j++) {
            if (input.counts_(i, j) > 0) input.matrix_(i, j) /= input.counts_(i, j);
            else input.matrix_(i, j) = 0.0;
            input.matrix_(j, i) = input.matrix_(i, j);
        }
    }

    double diag_mean = 0.0;
    double diag_variance = 0.0;
    double off_mean = 0.0;
    double off_variance = 0.0;
    summarize(input.matrix_, num_indi, diag_mean, diag_variance, off_mean, off_variance);
    LOGGER << "\nSummary of the GRM:" << std::endl;
    LOGGER << "Mean of diagonals = " << diag_mean << std::endl;
    LOGGER << "Variance of diagonals = " << diag_variance << std::endl;
    LOGGER << "Mean of off-diagonals = " << off_mean << std::endl;
    LOGGER << "Variance of off-diagonals = " << off_variance << std::endl;

    if (input.f3_) {
        #pragma omp parallel for
        for (int i = 0; i < num_indi; i++) {
            input.matrix_(i, i) = 0.0;
            double non_missing = 0.0;
            for (int j = 0; j < num_marker; j++) {
                if (input.genotypes_(i, j) < 1e5) {
                    input.matrix_(i, i) += input.genotypes_(i, j) *
                                           (input.genotypes_(i, j) + (input.mu_[input.include_[j]] - 1.0) * input.marker_sd_[j]);
                    non_missing += 1.0;
                }
            }
            input.matrix_(i, i) /= non_missing;
        }
    }

    if (input.inbred_) {
        #pragma omp parallel for
        for (int i = 0; i < num_indi; i++) {
            for (int j = 0; j <= i; j++) input.matrix_(i, j) *= 0.5;
        }
    }

    if (input.mlma_ && input.method_ == 0) {
        for (int j = 0; j < num_marker; j++) {
            if (std::fabs(input.marker_sd_[j]) < 1.0e-50) input.marker_sd_[j] = 0.0;
            else input.marker_sd_[j] = 1.0 / input.marker_sd_[j];
        }
        #pragma omp parallel for
        for (int i = 0; i < num_indi; i++) {
            for (int j = 0; j < num_marker; j++) {
                if (input.genotypes_(i, j) < 1e5) input.genotypes_(i, j) *= input.marker_sd_[j];
                else input.genotypes_(i, j) = 0.0;
            }
        }
    } else if (!input.mlma_) {
        dense_grm::Output output{input.matrix_, input.counts_,
                                 input.family_ids_, input.individual_ids_, input.keep_};
        dense_grm::write(output, input.output_prefix_, input.output_binary_);
    }
}
