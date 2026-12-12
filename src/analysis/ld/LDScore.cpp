#include "analysis/ld/LDScore.h"

#include "infra/Logger.h"

#include "linalg/Gemm.h"
#include "linalg/MatrixView.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <ostream>
#include <string>
#include <vector>

namespace {

Eigen::MatrixXf compute_gram(const gcta_linalg::ExecutionContext& context, const Eigen::MatrixXf& genotypes,
                             int start_col, int sub_size) {
    if (context.backend == gcta_linalg::BackendKind::Cuda || context.backend == gcta_linalg::BackendKind::Metal) {
        Eigen::MatrixXf product(sub_size, genotypes.cols());
        const gcta_linalg::ConstMatrixView<float> left_view(
            genotypes.data() + static_cast<Eigen::Index>(start_col) * genotypes.outerStride(), genotypes.rows(),
            sub_size, genotypes.outerStride());
        const gcta_linalg::ConstMatrixView<float> right_view(genotypes);
        gcta_linalg::MatrixView<float> out_view(product);
        gcta_linalg::gemm(context, left_view, right_view, out_view, gcta_linalg::Transpose::Yes,
                          gcta_linalg::Transpose::No);
        return product;
    }
    return genotypes.block(0, start_col, genotypes.rows(), sub_size).transpose() * genotypes;
}

template <typename Scalar>
void accumulate_split(const ld_score::Input& input, int size, int size_limit,
                      Eigen::MatrixXf& genotypes, ld_score::Vector<Scalar>& ssx_sqrt_inv,
                      double rsq_cutoff, ld_score::Vector<Scalar>& rsq_size,
                      ld_score::Vector<Scalar>& mean_rsq_sub, ld_score::Vector<Scalar>& max_rsq_sub,
                      int s1, int s2, bool second) {
    int j = 0;
    std::vector<int> points;
    points.push_back(0);
    for (int i = size_limit; i < size - size_limit; i += size_limit) {
        points.push_back(i - 1);
        points.push_back(i);
        j = i;
    }
    j = (size - j) / 2 + j;
    points.push_back(j - 1);
    points.push_back(j);
    points.push_back(size - 1);

    for (std::size_t i = 0; i + 1 < points.size(); i++) {
        const int sub_size = points[i + 1] - points[i] + 1;
        if (sub_size < 3) continue;

        ld_score::Vector<Scalar> ssx_sub = ssx_sqrt_inv.segment(points[i], sub_size);
        Eigen::MatrixXf rsq_sub = compute_gram(input.execution_context_, genotypes, points[i], sub_size);
        ld_score::Vector<Scalar> rsq_size_sub(sub_size), mean_sub(sub_size);
        ld_score::Vector<Scalar> max_sub = ld_score::Vector<Scalar>::Constant(sub_size, -1.0);

        #pragma omp parallel for
        for (int row = 0; row < sub_size; row++) {
            const int row_index = row + points[i];
            rsq_size_sub[row] = 0.0;
            mean_sub[row] = 0.0;
            for (int k = 0; k < size; k++) {
                if (second) {
                    if (row_index <= s1 && k <= s1) continue;
                    if (row_index >= s2 && k >= s2) continue;
                }
                if (k == row_index) continue;
                rsq_sub(row, k) *= ssx_sub[row] * ssx_sqrt_inv[k];
                rsq_sub(row, k) = rsq_sub(row, k) * rsq_sub(row, k);
                if (rsq_sub(row, k) >= rsq_cutoff) {
                    if (input.adjust_) mean_sub[row] += rsq_sub(row, k) - (1.0 - rsq_sub(row, k)) / (input.sample_count_ - 2.0);
                    else mean_sub[row] += rsq_sub(row, k);
                    rsq_size_sub[row] += 1.0;
                }
                if (rsq_sub(row, k) > max_sub[row]) max_sub[row] = rsq_sub(row, k);
            }
            if (rsq_size_sub[row] > 0.0) mean_sub[row] /= rsq_size_sub[row];
        }

        for (int row = 0, k = points[i]; row < sub_size; row++, k++) {
            mean_rsq_sub[k] = mean_sub[row];
            rsq_size[k] = rsq_size_sub[row];
            max_rsq_sub[k] = max_sub[row];
        }
    }
}

} // namespace

ld_score::Partitions ld_score::partition(const Input& input, int window_bp, int window_snp) {
    const unsigned long num_marker = input.include_.size();
    Partitions result;
    result.primary_.push_back(0);
    bool chromosome_start = true;
    for (unsigned long i = 1, j = 0; i < num_marker; i++) {
        if (i == num_marker - 1) {
            if (chromosome_start ||
                ((input.positions_[input.include_[i]] - input.positions_[input.include_[result.primary_[j]]] > 0.5 * window_bp) &&
                 (i - result.primary_[j] > 0.5 * window_snp))) {
                result.primary_.push_back(num_marker - 1);
            } else {
                result.primary_[j - 1] = result.primary_[j] = num_marker - 1;
            }
        } else if (input.chromosomes_[input.include_[i]] != input.chromosomes_[input.include_[result.primary_[j]]] ||
                   input.positions_[input.include_[i]] - input.positions_[input.include_[i - 1]] > 1e6) {
            if (chromosome_start ||
                ((input.positions_[input.include_[i - 1]] - input.positions_[input.include_[result.primary_[j]]] > 0.5 * window_bp) &&
                 (i - 1 - result.primary_[j] > 0.5 * window_snp))) {
                result.primary_.push_back(i - 1);
                j++;
                result.primary_.push_back(i);
                j++;
            } else {
                result.primary_[j - 1] = i - 1;
                result.primary_[j] = i;
            }
            chromosome_start = true;
        } else if ((input.positions_[input.include_[i]] - input.positions_[input.include_[result.primary_[j]]] > window_bp) &&
                   (i - result.primary_[j] >= static_cast<unsigned long>(window_snp))) {
            chromosome_start = false;
            result.primary_.push_back(i - 1);
            j++;
            result.primary_.push_back(i);
            j++;
        }
    }
    std::stable_sort(result.primary_.begin(), result.primary_.end());
    result.primary_.erase(std::unique(result.primary_.begin(), result.primary_.end()), result.primary_.end());

    for (std::size_t i = 1; i < result.primary_.size() && result.primary_.size() > 2; i++) {
        if (input.chromosomes_[input.include_[result.primary_[i - 1]]] == input.chromosomes_[input.include_[result.primary_[i]]] &&
            result.primary_[i] - result.primary_[i - 1] > 1) {
            const int midpoint = (result.primary_[i - 1] + result.primary_[i]) / 2;
            result.secondary_.push_back(midpoint);
            result.secondary_.push_back(midpoint + 1);
            result.limits_.push_back(result.primary_[i]);
            result.limits_.push_back(result.primary_[i]);
        }
    }
    return result;
}

template <typename Scalar>
void ld_score::accumulate(const Input& input, const std::vector<int>& points,
                          const std::vector<int>& limits, Vector<Scalar>& mean_rsq,
                          Vector<Scalar>& snp_num, Vector<Scalar>& max_rsq, bool second,
                          double rsq_cutoff, bool dominance) {
    int s1 = 0;
    int s2 = 0;
    const int size_limit = 10000;
    for (std::size_t i = 0; i + 1 < points.size(); i++) {
        if (input.chromosomes_[input.include_[points[i]]] != input.chromosomes_[input.include_[points[i + 1]]]) continue;
        const int size = points[i + 1] - points[i] + 1;
        if (size < 3) continue;
        if (second) {
            s1 = limits[i] - points[i];
            s2 = s1 + 1;
        } else {
            s1 = 0;
            s2 = size - 1;
        }

        Vector<Scalar> rsq_size(size), mean_sub(size);
        Vector<Scalar> max_sub = Vector<Scalar>::Constant(size, -1.0);
        std::vector<int> marker_indices(size);
        for (int j = points[i], k = 0; j <= points[i + 1]; j++, k++) marker_indices[k] = j;
        Eigen::MatrixXf genotypes = input.read_matrix_(marker_indices, dominance);
        Vector<Scalar> ssx_sqrt_inv(size);
        for (int j = 0; j < size; j++) {
            ssx_sqrt_inv[j] = genotypes.col(j).squaredNorm();
            if (ssx_sqrt_inv[j] < 1.0e-30) ssx_sqrt_inv[j] = 0.0;
            else ssx_sqrt_inv[j] = 1.0 / std::sqrt(ssx_sqrt_inv[j]);
        }

        if (size > size_limit) {
            accumulate_split(input, size, size_limit, genotypes, ssx_sqrt_inv, rsq_cutoff,
                             rsq_size, mean_sub, max_sub, s1, s2, second);
        } else {
            Eigen::MatrixXf rsq_sub = compute_gram(input.execution_context_, genotypes, 0, size);
            #pragma omp parallel for
            for (int j = 0; j < size; j++) {
                rsq_size[j] = 0.0;
                mean_sub[j] = 0.0;
                for (int k = 0; k < size; k++) {
                    if (second) {
                        if (j <= s1 && k <= s1) continue;
                        if (j >= s2 && k >= s2) continue;
                    }
                    if (k == j) continue;
                    rsq_sub(j, k) *= ssx_sqrt_inv[j] * ssx_sqrt_inv[k];
                    rsq_sub(j, k) = rsq_sub(j, k) * rsq_sub(j, k);
                    if (rsq_sub(j, k) >= rsq_cutoff) {
                        if (input.adjust_) mean_sub[j] += rsq_sub(j, k) - (1.0 - rsq_sub(j, k)) / (input.sample_count_ - 2.0);
                        else mean_sub[j] += rsq_sub(j, k);
                        rsq_size[j] += 1.0;
                    }
                    if (rsq_sub(j, k) > max_sub[j]) max_sub[j] = rsq_sub(j, k);
                }
                if (rsq_size[j] > 0.0) mean_sub[j] /= rsq_size[j];
            }
        }

        for (int j = 0, k = points[i]; j < size; j++, k++) {
            if (second) {
                if (rsq_size[j] > 0.0) {
                    mean_rsq[k] = (mean_rsq[k] * snp_num[k] + mean_sub[j] * rsq_size[j]) / (snp_num[k] + rsq_size[j]);
                    snp_num[k] += rsq_size[j];
                    if (max_rsq[k] < max_sub[j]) max_rsq[k] = max_sub[j];
                }
            } else {
                mean_rsq[k] = mean_sub[j];
                snp_num[k] = rsq_size[j];
                max_rsq[k] = max_sub[j];
            }
        }
    }
}

template <typename Scalar>
void ld_score::write(const Input& input, int window_size, double rsq_cutoff, bool dominance,
                     const std::vector<std::string>& snp_names, const std::vector<double>& mu,
                     const std::string& output_prefix) {
    const int num_marker = input.include_.size();
    LOGGER << "\nCalculating LD score for SNPs (block size of " << window_size / 1000
           << "Kb with an overlap of " << window_size / 2000 << "Kb between blocks); LD rsq threshold = "
           << rsq_cutoff << ") ... " << std::endl;
    if (dominance) LOGGER << "(SNP genotypes are coded for dominance effects)" << std::endl;
    if (input.adjust_) LOGGER << "LD rsq will be adjusted for chance correlation, i.e. rsq_adj = rsq - (1 - rsq) / (n -2)." << std::endl;
    const Partitions partitions = partition(input, window_size);

    Vector<Scalar> mean_rsq = Vector<Scalar>::Zero(num_marker);
    Vector<Scalar> snp_num = Vector<Scalar>::Zero(num_marker);
    Vector<Scalar> max_rsq = Vector<Scalar>::Zero(num_marker);
    accumulate(input, partitions.primary_, partitions.limits_, mean_rsq, snp_num, max_rsq, false, rsq_cutoff, dominance);
    if (partitions.secondary_.size() > 1) {
        accumulate(input, partitions.secondary_, partitions.limits_, mean_rsq, snp_num, max_rsq, true, rsq_cutoff, dominance);
    }

    const std::string filename = output_prefix + (dominance ? ".d.score.ld" : ".score.ld");
    std::ofstream output(filename.data());
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    output << "SNP chr bp MAF mean_rsq snp_num max_rsq ldscore" << std::endl;
    for (int i = 0; i < num_marker; i++) {
        output << snp_names[input.include_[i]] << " " << input.chromosomes_[input.include_[i]] << " "
               << input.positions_[input.include_[i]] << " ";
        double maf = 0.5 * mu[input.include_[i]];
        if (maf > 0.5) maf = 1.0 - maf;
        const double ldscore = 1.0 + mean_rsq[i] * snp_num[i];
        output << maf << " " << mean_rsq[i] << " " << snp_num[i] << " " << max_rsq[i] << " " << ldscore << "\n";
    }
    output << std::endl;
    LOGGER << "LD score for " << num_marker << " SNPs have been saved in the file [" + filename + "]." << std::endl;
}

template void ld_score::accumulate<float>(const Input&, const std::vector<int>&,
                                          const std::vector<int>&, Vector<float>&, Vector<float>&, Vector<float>&, bool, double, bool);
template void ld_score::accumulate<double>(const Input&, const std::vector<int>&,
                                           const std::vector<int>&, Vector<double>&, Vector<double>&, Vector<double>&, bool, double, bool);
template void ld_score::write<float>(const Input&, int, double, bool,
                                     const std::vector<std::string>&, const std::vector<double>&, const std::string&);
template void ld_score::write<double>(const Input&, int, double, bool,
                                      const std::vector<std::string>&, const std::vector<double>&, const std::string&);
