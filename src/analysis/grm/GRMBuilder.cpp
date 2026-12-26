#include "infra/numeric_backend.h"

#include "analysis/grm/GRMBuilder.h"

#include "analysis/grm/DenseGRM.h"

#include "infra/Logger.h"
#include "infra/popcount.hpp"

#include <Eigen/Dense>

#include "linalg/Buffer.hpp"
#include "linalg/Gemm.h"
#include "linalg/Syrk.h"

#include <cmath>
#include <cstdint>
#include <limits>
#include <ostream>
#include <vector>

namespace {

void summarize(const Eigen::MatrixXd& matrix, int num_indi, double& diag_mean, double& diag_variance,
               double& off_mean, double& off_variance) {
    // The product can include unmatched trailing rows after subpopulation matching.
    const auto retained_diagonal = matrix.diagonal().head(num_indi);
    if (num_indi == 0) {
        diag_mean = std::numeric_limits<double>::quiet_NaN();
        diag_variance = -0.0;
    } else {
        diag_mean = retained_diagonal.mean();
        diag_variance =
            (retained_diagonal - Eigen::VectorXd::Constant(num_indi, diag_mean)).squaredNorm() / (num_indi - 1.0);
    }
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
        std::vector<int> missing_counts(num_indi, 0);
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
                    missing_counts[i]++;
                }
            }
        }
        std::uint64_t total_missing = 0;
        for (int count : missing_counts) total_missing += static_cast<std::uint64_t>(count);
        const std::uint64_t total_cells =
            static_cast<std::uint64_t>(num_indi) * static_cast<std::uint64_t>(num_marker);
        input.counts_.resize(num_indi, num_indi);
        if (total_missing * 64 > total_cells) {
            const int num_words = (num_marker + 63) / 64;
            std::vector<std::uint64_t> missing_masks(static_cast<std::size_t>(num_indi) * num_words, 0);
            #pragma omp parallel for
            for (int i = 0; i < num_indi; i++) {
                std::uint64_t* sample_mask =
                    missing_masks.data() + static_cast<std::size_t>(i) * num_words;
                for (int position : missing_positions[i]) {
                    sample_mask[position >> 6] |= std::uint64_t{1} << (position & 63);
                }
            }
            missing_positions.clear();
            missing_positions.shrink_to_fit();
            valid.clear();
            valid.shrink_to_fit();
            #pragma omp parallel for
            for (int i = 0; i < num_indi; i++) {
                const std::uint64_t* sample_mask =
                    missing_masks.data() + static_cast<std::size_t>(i) * num_words;
                for (int j = 0; j <= i; j++) {
                    const std::uint64_t* other_mask =
                        missing_masks.data() + static_cast<std::size_t>(j) * num_words;
                    int intersection = 0;
                    for (int word = 0; word < num_words; word++) {
                        intersection += infra::popcount64(sample_mask[word] & other_mask[word]);
                    }
                    const int count = num_marker - missing_counts[i] - missing_counts[j] + intersection;
                    input.counts_(i, j) = count;
                    input.counts_(j, i) = count;
                }
            }
        } else {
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
        }
    } else {
        input.counts_ = Eigen::MatrixXf::Constant(num_indi, num_indi, num_marker);
    }

    // The product follows genotypes_, not the retained-sample count: subpopulation
    // matching can shrink keep_ to empty after recoding, while the legacy Eigen
    // product (and the pinned downstream artifacts) always cover the full matrix.
    // Compute lower triangle of X * X^T via syrk_lower (~2x fewer FLOPs than
    // full GEMM) when explicitly opted in or on a GPU with matching dimensions;
    // keep full GEMM when product_dim != num_indi (subpopulation edge case) or
    // on the default pinned CPU path so legacy artifacts stay bit-identical.
    const Eigen::Index product_dim = input.genotypes_.rows();
    {
        gcta_linalg::Buffer<float> product(product_dim, product_dim);
#ifdef GCTA_GRM_SYRK
        product.view().map().setZero();
        gcta_linalg::syrk_lower(context, gcta_linalg::ConstMatrixView<float>(input.genotypes_), product.view());
#else
        if (product_dim == num_indi &&
            (context.backend == gcta_linalg::BackendKind::Cuda ||
             context.backend == gcta_linalg::BackendKind::Metal)) {
            gcta_linalg::syrk_lower(context, gcta_linalg::ConstMatrixView<float>(input.genotypes_), product.view());
        } else {
            gcta_linalg::gemm(context, gcta_linalg::ConstMatrixView<float>(input.genotypes_),
                              gcta_linalg::ConstMatrixView<float>(input.genotypes_), product.view(),
                              gcta_linalg::Transpose::No, gcta_linalg::Transpose::Yes);
        }
#endif
        // Release the genotype matrix before allocating the N x N double GRM
        // when no downstream step (f3_ diagonal or MLMA) needs it, avoiding
        // holding genotypes_ + product + matrix_ simultaneously in RAM.
        if (!input.f3_ && !input.mlma_) {
            input.genotypes_.resize(0, 0);
        }
        if (input.method_ == 1) input.counts_ = input.counts_.array() * input.marker_sd_.mean();
        input.matrix_.resize(product_dim, product_dim);
        if (product_dim != num_indi) {
            input.matrix_ = product.view().map().cast<double>();
        }
        const float* product_data = product.view().data();
        const Eigen::Index product_stride = product.view().outer_stride();
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < num_indi; j++) {
            const float* src_col = product_data + static_cast<Eigen::Index>(j) * product_stride;
            for (int i = j; i < num_indi; i++) {
                const double denom = input.counts_(i, j);
                const double val = denom > 0.0 ? static_cast<double>(src_col[i]) / denom : 0.0;
                input.matrix_(i, j) = val;
                input.matrix_(j, i) = val;
            }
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
