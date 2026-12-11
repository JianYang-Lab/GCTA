#include "analysis/ld/LDMultiScore.h"

#include "analysis/ld/LDScore.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

template <typename Scalar>
void accumulate_split(const ld_score::Input& input, int size, int size_limit,
                      Eigen::MatrixXf& genotypes, Eigen::MatrixXf& set_genotypes,
                      const std::vector<int>& used, ld_score::Vector<Scalar>& ssx_sqrt_inv,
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
        Eigen::MatrixXf rsq_sub = genotypes.block(0, points[i], input.sample_count_, sub_size).transpose() * set_genotypes;
        ld_score::Vector<Scalar> rsq_size_sub = ld_score::Vector<Scalar>::Zero(sub_size);
        ld_score::Vector<Scalar> mean_sub = ld_score::Vector<Scalar>::Zero(sub_size);
        ld_score::Vector<Scalar> max_sub = ld_score::Vector<Scalar>::Constant(sub_size, -1.0);

        #pragma omp parallel for
        for (int row = 0; row < sub_size; row++) {
            const int row_index = row + points[i];
            rsq_size_sub[row] = 0.0;
            mean_sub[row] = 0.0;
            for (std::size_t k = 0; k < used.size(); k++) {
                const int col_index = used[k];
                if (second) {
                    if (row_index <= s1 && col_index <= s1) continue;
                    if (row_index >= s2 && col_index >= s2) continue;
                }
                if (col_index == row_index) continue;
                rsq_sub(row, k) *= ssx_sub[row] * ssx_sqrt_inv[col_index];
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

ld_multi_score::Membership ld_multi_score::membership(
    const std::vector<std::string>& snp_names, const std::vector<int>& include,
    const std::vector<std::vector<std::string>>& set_names) {
    Membership result;
    result.set_flags_.assign(set_names.size(), std::vector<bool>(include.size(), false));
    result.match_counts_.assign(set_names.size(), 0);

    // Insertion keeps the first include column when SNP names are duplicated.
    std::map<std::string, int> snp_map;
    const int num_include = static_cast<int>(include.size());
    for (int i = 0; i < num_include; i++) {
        snp_map.insert(std::make_pair(snp_names[include[i]], i));
    }
    const auto end = snp_map.end();
    for (std::size_t i = 0; i < set_names.size(); i++) {
        for (std::size_t j = 0; j < set_names[i].size(); j++) {
            const auto found = snp_map.find(set_names[i][j]);
            if (found == end) continue;
            result.set_flags_[i][found->second] = true;
            result.match_counts_[i]++;
        }
    }
    return result;
}

template <typename Scalar>
void ld_multi_score::accumulate(const ld_score::Input& input, const std::vector<int>& points,
                                const std::vector<int>& limits,
                                const std::vector<std::vector<bool>>& set_flags,
                                std::vector<ld_score::Vector<Scalar>>& mean_rsq,
                                std::vector<ld_score::Vector<Scalar>>& snp_num,
                                std::vector<ld_score::Vector<Scalar>>& max_rsq, bool second,
                                double rsq_cutoff, bool dominance) {
    int s1 = 0;
    int s2 = 0;
    const int size_limit = 10000;
    const int set_count = set_flags.size();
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

        std::vector<int> marker_indices(size);
        for (int j = points[i], k = 0; j <= points[i + 1]; j++, k++) marker_indices[k] = j;
        Eigen::MatrixXf genotypes = input.read_matrix_(marker_indices, dominance);
        ld_score::Vector<Scalar> ssx_sqrt_inv(size);
        for (int j = 0; j < size; j++) {
            ssx_sqrt_inv[j] = genotypes.col(j).squaredNorm();
            if (ssx_sqrt_inv[j] < 1.0e-30) ssx_sqrt_inv[j] = 0.0;
            else ssx_sqrt_inv[j] = 1.0 / std::sqrt(ssx_sqrt_inv[j]);
        }

        for (int set_index = 0; set_index < set_count; set_index++) {
            std::vector<int> used;
            std::vector<bool> set_flag_sub(size);
            for (int j = 0, k = points[i]; j < size; j++, k++) {
                if (set_flags[set_index][k]) {
                    used.push_back(j);
                    set_flag_sub[j] = true;
                } else {
                    set_flag_sub[j] = false;
                }
            }

            const int set_size = used.size();
            if (set_size < 1) continue;
            Eigen::MatrixXf set_genotypes(input.sample_count_, set_size);
            for (int j = 0; j < set_size; j++) set_genotypes.col(j) = genotypes.col(used[j]);

            ld_score::Vector<Scalar> rsq_size = ld_score::Vector<Scalar>::Zero(size);
            ld_score::Vector<Scalar> mean_sub = ld_score::Vector<Scalar>::Zero(size);
            ld_score::Vector<Scalar> max_sub = ld_score::Vector<Scalar>::Constant(size, -1.0);
            if (size > size_limit) {
                accumulate_split(input, size, size_limit, genotypes, set_genotypes, used, ssx_sqrt_inv,
                                 rsq_cutoff, rsq_size, mean_sub, max_sub, s1, s2, second);
            } else {
                Eigen::MatrixXf rsq_sub = genotypes.transpose() * set_genotypes;
                #pragma omp parallel for
                for (int j = 0; j < size; j++) {
                    rsq_size[j] = 0.0;
                    mean_sub[j] = 0.0;
                    for (int k = 0; k < set_size; k++) {
                        const int col_index = used[k];
                        if (second) {
                            if (j <= s1 && col_index <= s1) continue;
                            if (j >= s2 && col_index >= s2) continue;
                        }
                        if (col_index == j) continue;
                        rsq_sub(j, k) *= ssx_sqrt_inv[j] * ssx_sqrt_inv[col_index];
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
                        mean_rsq[set_index][k] = (mean_rsq[set_index][k] * snp_num[set_index][k] + mean_sub[j] * rsq_size[j]) /
                                                 (snp_num[set_index][k] + rsq_size[j]);
                        snp_num[set_index][k] += rsq_size[j];
                        if (max_rsq[set_index][k] < max_sub[j]) max_rsq[set_index][k] = max_sub[j];
                    }
                } else {
                    mean_rsq[set_index][k] = mean_sub[j];
                    snp_num[set_index][k] = rsq_size[j];
                    max_rsq[set_index][k] = max_sub[j];
                }
            }
        }
    }
}

template <typename Scalar>
void ld_multi_score::write(const ld_score::Input& input, int window_size, double rsq_cutoff, bool dominance,
                           const std::vector<std::vector<bool>>& set_flags,
                           const std::vector<std::string>& snp_names, const std::vector<double>& mu,
                           const std::string& output_prefix) {
    const int num_marker = input.include_.size();
    const int set_count = set_flags.size();
    LOGGER << "\nCalculating multi-component LD score for SNPs (block size of " << window_size / 1000
           << "Kb with an overlap of " << window_size / 2000 << "Kb between blocks); LD rsq threshold = "
           << rsq_cutoff << ") ... " << std::endl;
    if (dominance) LOGGER << "(SNP genotypes are coded for dominance effects)" << std::endl;
    if (input.adjust_) LOGGER << "LD rsq will be adjusted for chance correlation, i.e. rsq_adj = rsq - (1 - rsq) / (n -2)." << std::endl;
    const ld_score::Partitions partitions = ld_score::partition(input, window_size);

    std::vector<ld_score::Vector<Scalar>> mean_rsq(set_count), snp_num(set_count), max_rsq(set_count);
    for (int i = 0; i < set_count; i++) {
        mean_rsq[i] = ld_score::Vector<Scalar>::Zero(num_marker);
        snp_num[i] = ld_score::Vector<Scalar>::Zero(num_marker);
        max_rsq[i] = ld_score::Vector<Scalar>::Zero(num_marker);
    }
    accumulate(input, partitions.primary_, partitions.limits_, set_flags, mean_rsq, snp_num, max_rsq, false, rsq_cutoff, dominance);
    if (partitions.secondary_.size() > 1) {
        accumulate(input, partitions.secondary_, partitions.limits_, set_flags, mean_rsq, snp_num, max_rsq, true, rsq_cutoff, dominance);
    }

    const std::string filename = output_prefix + (dominance ? ".d.multi_score.ld" : ".multi_score.ld");
    std::ofstream output(filename.data());
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    output << "SNP chr bp MAF";
    for (int j = 0; j < set_count; j++) {
        output << " mean_rsq_" << j + 1 << " snp_num_" << j + 1 << " max_rsq" << j + 1 << " ldscore" << j + 1;
    }
    output << std::endl;
    double ldscore = 0.0;
    for (int i = 0; i < num_marker; i++) {
        output << snp_names[input.include_[i]] << " " << input.chromosomes_[input.include_[i]] << " "
               << input.positions_[input.include_[i]] << " ";
        double maf = 0.5 * mu[input.include_[i]];
        if (maf > 0.5) maf = 1.0 - maf;
        output << maf;
        for (int j = 0; j < set_count; j++) {
            ldscore = 1.0 + mean_rsq[j][i] * snp_num[j][i];
            output << " " << mean_rsq[j][i] << " " << snp_num[j][i] << " " << max_rsq[j][i];
        }
        output << std::endl;
    }
    output << std::endl;
    LOGGER << "LD score for " << num_marker << " SNPs have been saved in the file [" + filename + "]." << std::endl;
}

template void ld_multi_score::accumulate<float>(const ld_score::Input&, const std::vector<int>&,
                                                const std::vector<int>&, const std::vector<std::vector<bool>>&,
                                                std::vector<ld_score::Vector<float>>&, std::vector<ld_score::Vector<float>>&,
                                                std::vector<ld_score::Vector<float>>&, bool, double, bool);
template void ld_multi_score::accumulate<double>(const ld_score::Input&, const std::vector<int>&,
                                                 const std::vector<int>&, const std::vector<std::vector<bool>>&,
                                                 std::vector<ld_score::Vector<double>>&, std::vector<ld_score::Vector<double>>&,
                                                 std::vector<ld_score::Vector<double>>&, bool, double, bool);
template void ld_multi_score::write<float>(const ld_score::Input&, int, double, bool,
                                           const std::vector<std::vector<bool>>&, const std::vector<std::string>&,
                                           const std::vector<double>&, const std::string&);
template void ld_multi_score::write<double>(const ld_score::Input&, int, double, bool,
                                            const std::vector<std::vector<bool>>&, const std::vector<std::string>&,
                                            const std::vector<double>&, const std::string&);
