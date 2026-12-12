#include "infra/numeric_backend.h"

#include "analysis/ld/LDMax.h"

#include "analysis/ld/LDScore.h"

#include "infra/Logger.h"
#include "infra/symmetric_eigen.h"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <ostream>
#include <string>
#include <vector>

ld_max::Partitions ld_max::partition(const ld_score::Input& input, int window_bp, int window_snp) {
    const unsigned long num_marker = input.include_.size();
    Partitions result;
    result.primary_.push_back(0);
    for (unsigned long i = 1, j = 0; i < num_marker; i++) {
        if (i == num_marker - 1) {
            result.primary_.push_back(num_marker - 1);
        } else if (input.chromosomes_[input.include_[i]] != input.chromosomes_[input.include_[result.primary_[j]]] ||
                   input.positions_[input.include_[i]] - input.positions_[input.include_[i - 1]] > 1e6) {
            result.primary_.push_back(i - 1);
            j++;
            result.primary_.push_back(i);
            j++;
        } else if ((input.positions_[input.include_[i]] - input.positions_[input.include_[result.primary_[j]]] > window_bp) ||
                   (i - result.primary_[j] >= static_cast<unsigned long>(window_snp))) {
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
void ld_max::accumulate(const ld_score::Input& input, const std::vector<int>& points,
                        ld_score::Vector<Scalar>& multi_rsq, ld_score::Vector<Scalar>& multi_rsq_adj,
                        ld_score::Vector<Scalar>& max_rsq, std::vector<int>& max_pos,
                        double rsq_cutoff, bool dominance) {
    for (std::size_t i = 0; i + 1 < points.size(); i++) {
        if (input.chromosomes_[input.include_[points[i]]] != input.chromosomes_[input.include_[points[i + 1]]]) continue;
        const int size = points[i + 1] - points[i] + 1;
        if (size < 3) continue;

        std::vector<int> marker_indices(size);
        for (int j = points[i], k = 0; j <= points[i + 1]; j++, k++) marker_indices[k] = j;
        Eigen::MatrixXf genotypes = input.read_matrix_(marker_indices, dominance);
        ld_score::Vector<Scalar> ssx_sqrt_inv(size);
        for (int j = 0; j < size; j++) {
            ssx_sqrt_inv[j] = genotypes.col(j).squaredNorm();
            if (ssx_sqrt_inv[j] < 1.0e-30) ssx_sqrt_inv[j] = 0.0;
            else ssx_sqrt_inv[j] = 1.0 / std::sqrt(ssx_sqrt_inv[j]);
        }

        Eigen::MatrixXf rsq_sub = genotypes.transpose() * genotypes;
        #pragma omp parallel for
        for (int j = 0; j < size; j++) {
            rsq_sub(j, j) = 1.0;
            for (int k = j + 1; k < size; k++) {
                rsq_sub(j, k) *= ssx_sqrt_inv[j] * ssx_sqrt_inv[k];
                rsq_sub(k, j) = rsq_sub(j, k);
            }
        }

        const infra::SymmetricEigenFloat pca = infra::symmetric_eigen_float(rsq_sub);
        Eigen::VectorXf inverse_eigenvalues = pca.eigenvalues_;
        double effective = 0.0;
        for (int j = 0; j < size; j++) {
            if (inverse_eigenvalues(j) < 1e-5) inverse_eigenvalues(j) = 0.0;
            else {
                inverse_eigenvalues(j) = 1.0 / inverse_eigenvalues(j);
                effective++;
            }
        }

        LOGGER << "size = " << size << "; eff_m = " << effective << std::endl;
        Eigen::MatrixXf inverse = pca.eigenvectors_ * inverse_eigenvalues.asDiagonal() * pca.eigenvectors_.transpose();
        inverse = inverse.array();
        Eigen::VectorXf q_diagonal(size);
        for (int j = 0; j < size; j++) q_diagonal(j) = inverse.col(j).dot(rsq_sub.row(j).transpose());
        Eigen::VectorXf multi(size);
        for (int j = 0; j < size; j++) {
            if (std::fabs(q_diagonal[j] - 1.0) < 0.01) multi[j] = 1.0 - 1.0 / inverse(j, j);
            else multi[j] = 1.0;
            if (multi[j] > 1.0) multi[j] = 1.0;
        }
        const Eigen::VectorXf multi_adjusted = multi.array() -
                                               (1.0 - multi.array()) * (effective / (static_cast<double>(input.sample_count_) - effective - 1.0));

        rsq_sub.diagonal() = Eigen::VectorXf::Zero(size);
        rsq_sub = rsq_sub.array() * rsq_sub.array();
        Eigen::VectorXf maximum(size);
        std::vector<int> maximum_positions(size);
        Eigen::VectorXf::Index maximum_position;
        for (int j = 0; j < size; j++) {
            rsq_sub.col(j).maxCoeff(&maximum_position);
            maximum_positions[j] = static_cast<int>(maximum_position);
            maximum[j] = rsq_sub.col(j)[maximum_positions[j]];
            if (multi[j] < maximum[j]) multi[j] = maximum[j];
        }

        for (int j = 0, k = points[i]; j < size; j++, k++) {
            if (multi_rsq_adj[k] <= multi_adjusted[j]) {
                multi_rsq[k] = multi[j];
                multi_rsq_adj[k] = multi_adjusted[j];
            }
            if (max_rsq[k] < maximum[j]) {
                max_rsq[k] = maximum[j];
                max_pos[k] = maximum_positions[j] + points[i];
            }
        }
    }
}

template <typename Scalar>
void ld_max::write(const ld_score::Input& input, int window_size, double rsq_cutoff, bool dominance,
                   const std::vector<std::string>& snp_names, const std::vector<double>& mu,
                   const std::string& output_prefix) {
    const int num_marker = input.include_.size();
    const int max_size = 0.3 * input.sample_count_;
    LOGGER << "Calculating maximum LD rsq between SNPs (block size of " << window_size / 1000
           << "Kb with an overlap of " << window_size / 2000 << "Kb between blocks; LD rsq threshold = "
           << rsq_cutoff << ") ... " << std::endl;
    LOGGER << "(Maximum number of SNPs allowed in a block = " << max_size << " due to computational limitation)" << std::endl;
    if (dominance) LOGGER << "(SNP genotypes are coded for dominance effects)" << std::endl;

    const Partitions partitions = ld_max::partition(input, window_size, max_size);
    ld_score::Vector<Scalar> multi_rsq = ld_score::Vector<Scalar>::Constant(num_marker, -1.0);
    ld_score::Vector<Scalar> max_rsq = ld_score::Vector<Scalar>::Constant(num_marker, -999.0);
    ld_score::Vector<Scalar> multi_rsq_adj = ld_score::Vector<Scalar>::Constant(num_marker, -999.0);
    std::vector<int> max_pos(num_marker);
    accumulate(input, partitions.primary_, multi_rsq, multi_rsq_adj, max_rsq, max_pos, rsq_cutoff, dominance);
    if (partitions.secondary_.size() > 1) {
        accumulate(input, partitions.secondary_, multi_rsq, multi_rsq_adj, max_rsq, max_pos, rsq_cutoff, dominance);
    }

    const std::string filename = output_prefix + (dominance ? ".d.max_rsq.ld" : ".max_rsq.ld");
    std::ofstream output(filename.data());
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    output << "SNP freq max_rsq max_snp multi_rsq multi_rsq_adj" << std::endl;
    for (int i = 0; i < num_marker; i++) {
        if (max_rsq[i] > 0.0 || multi_rsq[i] > -998.0) {
            output << snp_names[input.include_[i]] << " " << 0.5 * mu[input.include_[i]] << " "
                   << max_rsq[i] << " " << snp_names[input.include_[max_pos[i]]] << " "
                   << multi_rsq[i] << " " << multi_rsq_adj[i] << std::endl;
        } else {
            output << snp_names[input.include_[i]] << " " << 0.5 * mu[input.include_[i]] << " NA NA NA NA" << std::endl;
        }
    }
    output << std::endl;
    LOGGER << "Maximum LD rsq for " << num_marker << " SNPs have been saved in the file [" + filename + "]." << std::endl;
}

template void ld_max::accumulate<float>(const ld_score::Input&, const std::vector<int>&,
                                        ld_score::Vector<float>&, ld_score::Vector<float>&, ld_score::Vector<float>&,
                                        std::vector<int>&, double, bool);
template void ld_max::accumulate<double>(const ld_score::Input&, const std::vector<int>&,
                                         ld_score::Vector<double>&, ld_score::Vector<double>&, ld_score::Vector<double>&,
                                         std::vector<int>&, double, bool);
template void ld_max::write<float>(const ld_score::Input&, int, double, bool,
                                   const std::vector<std::string>&, const std::vector<double>&, const std::string&);
template void ld_max::write<double>(const ld_score::Input&, int, double, bool,
                                    const std::vector<std::string>&, const std::vector<double>&, const std::string&);
