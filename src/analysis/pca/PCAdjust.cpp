#include "analysis/pca/PCAdjust.h"

#include "analysis/stat/StatLib.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <functional>
#include <istream>
#include <iterator>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

void pc_adjust::write_adjusted(std::ostream& out, const std::vector<AdjustedRecord>& records) {
    out << "SNP\tA1\tA2\tfreq\tb\tse\tp\tN\tbC\tbzx" << std::endl;
    for (const AdjustedRecord& record : records) {
        out << record.snp_ << "\t" << record.a1_ << "\t" << record.a2_ << "\t" << record.freq_
            << "\t" << record.beta_ << "\t" << record.se_ << "\t" << record.pval_ << "\t" << record.sample_size_
            << "\t" << record.adjusted_beta_ << "\t" << record.bzx_ << std::endl;
    }
}

void pc_adjust::read_first_column(std::istream& input, const std::function<void(int)>& warn,
                                  const std::function<void(const std::string&)>& consume) {
    int line_number = 0;
    std::string line;
    while (std::getline(input, line)) {
        line_number++;
        std::istringstream linebuf(line);
        std::istream_iterator<std::string> begin(linebuf), end;
        std::vector<std::string> line_elements(begin, end);
        if (line_elements.size() > 1) warn(line_number);
        consume(line_elements[0]);
    }
}

int pc_adjust::window_end(int start, const std::vector<int>& remain,
                          const std::vector<int>& chromosomes, const std::vector<int>& positions,
                          int window_size) {
    int num_remain = remain.size();
    if (start < 0 || start >= num_remain) return num_remain - 1;
    int snp_index = start, snp_test_start = remain[start], snp_test_end = 0;

    while (1) {
        snp_index++;
        if (snp_index >= num_remain) break;
        snp_test_end = remain[snp_index];
        if (chromosomes[snp_test_end] == chromosomes[snp_test_start] && abs(positions[snp_test_end] - positions[snp_test_start]) < window_size) {
            continue;
        } else break;
    }
    return --snp_index;
}

void pc_adjust::adjust(const Input& input,
                       const std::function<void(int, Eigen::VectorXd&)>& read_genotype,
                       const Eigen::VectorXd& bzy, const Eigen::VectorXd& bxy_hat,
                       Eigen::VectorXd& bzy_adj, Eigen::VectorXd& bzx_hat) {
    int num_snp = input.include_.size(), num_samples = input.sample_count_, ncovar = input.meta_beta_.cols();

    // Estimate var(z)
    Eigen::VectorXd msx(num_snp);
    Eigen::VectorXd msx_std(num_snp);
    for (int i = 0; i < num_snp; i++) {
        Eigen::VectorXd genotypes(num_samples);
        // The callback reads include positions, not the genotype indices in include.
        read_genotype(i, genotypes);
        msx(i) = genotypes.squaredNorm() / (double)(num_samples - 1);
        // A monomorphic marker has no standardized genotype; keeping a unit
        // scale avoids the 0/0 that used to turn the whole window into NaN.
        msx_std(i) = msx(i) > 0.0 ? std::sqrt(msx(i)) : 1.0;
    }

    // Open the window
    int snp_start = -1, snp_end = -1, snp_buf1_start = -1, snp_buf1_end = -1, snp_buf2_start = -1, snp_buf2_end = -1;
    snp_start = 0;
    snp_end = pc_adjust::window_end(snp_start, input.include_, input.chromosomes_, input.positions_, input.window_size_);
    snp_buf2_start = snp_end + 1;
    snp_buf2_end = pc_adjust::window_end(snp_buf2_start, input.include_, input.chromosomes_, input.positions_, input.window_size_);
    // adjust SNP effects
    Eigen::VectorXd bxy_adj(ncovar);
    for (int i = 0; i < ncovar; i++) bxy_adj(i) = bxy_hat(i) / input.eigenvalues_[i];
    Eigen::VectorXd snp_delta = (input.meta_beta_.array() * input.meta_n_.array()).matrix() * bxy_adj;

    Eigen::VectorXd bxy_adj2(ncovar);
    for (int i = 0; i < ncovar; i++) bxy_adj2(i) = 1 / input.eigenvalues_[i];
    Eigen::VectorXd snp_delta2 = (input.meta_beta_.array() * input.meta_n_.array()).matrix() * bxy_adj2;

    // determine start and end of each chromosome
    std::vector<int> chr_start_index, chr_end_index;
    chr_start_index.push_back(input.chromosomes_[0]);
    for (int i = 1, j = 0; i < num_snp; i++) {
        if (input.chromosomes_[i] == chr_start_index[j]) continue;
        chr_start_index.push_back(i);
        chr_end_index.push_back(i - 1);
    }
    chr_end_index.push_back(num_snp - 1);
    int nchr = chr_start_index.size();

    Eigen::MatrixXd x_sub, x_sub_buf2;
    Eigen::MatrixXd ztz_buf1, ztz_in, ztz_buf2;
    while (1) {
        int num_snp_in_left_buffer = snp_buf1_end - snp_buf1_start + 1, num_snp_in_window = snp_end - snp_start + 1, num_snp_in_right_buffer = snp_buf2_end - snp_buf2_start + 1;

        Eigen::VectorXd genotypes(num_samples);

        if (num_snp_in_left_buffer == 1) {
            // the first iteration
            // re-code for SNPs in the window
            x_sub.resize(num_samples, num_snp_in_window);
            for (int i = snp_start; i <= snp_end; i++) {
                read_genotype(i, genotypes);
                genotypes = genotypes / msx_std(i);
                x_sub.col(i - snp_start) = genotypes;
            }
        } else {
            x_sub = x_sub_buf2;
        }
        // buf 1
        if (num_snp_in_left_buffer > 1) {
            ztz_buf1 = ztz_buf2.transpose();
        }
        // within window
        ztz_in = x_sub.transpose() * x_sub / (double)(num_samples - 1);
        // buf 2
        if (num_snp_in_right_buffer > 1) {
            // re-code for SNPs in the left buf window
            x_sub_buf2.resize(num_samples, num_snp_in_right_buffer);
            for (int i = snp_buf2_start; i <= snp_buf2_end; i++) {
                read_genotype(i, genotypes);
                genotypes = genotypes / msx_std(i);
                x_sub_buf2.col(i - snp_buf2_start) = genotypes;
            }
            ztz_buf2 = x_sub.transpose() * x_sub_buf2 / (double)(num_samples - 1);
        }
        // adjust SNP effect
        Eigen::VectorXd left_effect(num_snp_in_window), within_effect(num_snp_in_window), right_effect(num_snp_in_window);
        left_effect.setZero(num_snp_in_window);
        within_effect.setZero(num_snp_in_window);
        right_effect.setZero(num_snp_in_window);
        if (num_snp_in_left_buffer > 1) left_effect = (ztz_buf1 * snp_delta.segment(snp_buf1_start, num_snp_in_left_buffer)).array() / msx_std.segment(snp_start, num_snp_in_window).array();
        within_effect = (ztz_in * snp_delta.segment(snp_start, num_snp_in_window)).array() / msx_std.segment(snp_start, num_snp_in_window).array();
        if (num_snp_in_right_buffer > 1) right_effect = (ztz_buf2 * snp_delta.segment(snp_buf2_start, num_snp_in_right_buffer)).array() / msx_std.segment(snp_start, num_snp_in_window).array();
        Eigen::VectorXd bzy_delta(num_snp_in_window);
        int nsnp_region = num_snp_in_window;
        if (num_snp_in_left_buffer > 1) nsnp_region += num_snp_in_left_buffer;
        if (num_snp_in_right_buffer > 1) nsnp_region += num_snp_in_right_buffer;
        bzy_delta = bzy.segment(snp_start, num_snp_in_window) - (left_effect + within_effect + right_effect) / (double)nsnp_region;
        bzy_adj.segment(snp_start, num_snp_in_window) = bzy_delta;

        // Test bzx
        Eigen::VectorXd t1(num_snp_in_window), t2(num_snp_in_window), t3(num_snp_in_window);
        t1.setZero(num_snp_in_window);
        t2.setZero(num_snp_in_window);
        t3.setZero(num_snp_in_window);
        if (num_snp_in_left_buffer > 1) t1 = (ztz_buf1 * snp_delta2.segment(snp_buf1_start, num_snp_in_left_buffer)).array() / msx_std.segment(snp_start, num_snp_in_window).array();
        t2 = (ztz_in * snp_delta2.segment(snp_start, num_snp_in_window)).array() / msx_std.segment(snp_start, num_snp_in_window).array();
        if (num_snp_in_right_buffer > 1) t3 = (ztz_buf2 * snp_delta2.segment(snp_buf2_start, num_snp_in_right_buffer)).array() / msx_std.segment(snp_start, num_snp_in_window).array();
        Eigen::VectorXd bzx_delta(num_snp_in_window);
        bzx_delta = (t1 + t2 + t3) / (double)nsnp_region;
        bzx_hat.segment(snp_start, num_snp_in_window) = bzx_delta;

        // move the window
        if (snp_end == num_snp - 1) break;
        bool end_chr_flag1 = false, end_chr_flag2 = false;
        for (int i = 0; i < nchr; i++) {
            if (snp_end == chr_end_index[i])
                end_chr_flag1 = true;
            if (snp_buf2_end == chr_end_index[i])
                end_chr_flag2 = true;
        }
        if (end_chr_flag1) {
            snp_buf1_start = snp_buf1_end = -1;
            snp_start = snp_end + 1;
            snp_end = pc_adjust::window_end(snp_start, input.include_, input.chromosomes_, input.positions_, input.window_size_);
            snp_buf2_start = snp_end + 1;
            snp_buf2_end = pc_adjust::window_end(snp_buf2_start, input.include_, input.chromosomes_, input.positions_, input.window_size_);
        } else if (end_chr_flag2) {
            snp_buf1_start = snp_start;
            snp_buf1_end = snp_end;
            snp_start = snp_buf2_start;
            snp_end = snp_buf2_end;
            snp_buf2_start = snp_buf2_end = -1;
        } else {
            snp_buf1_start = snp_start;
            snp_buf1_end = snp_end;
            snp_start = snp_buf2_start;
            snp_end = snp_buf2_end;
            snp_buf2_start = snp_end + 1;
            snp_buf2_end = pc_adjust::window_end(snp_buf2_start, input.include_, input.chromosomes_, input.positions_, input.window_size_);
        }
    }
}

std::vector<std::string> pc_adjust::update_snp_freq(const std::vector<std::string>& meta_names,
                                                    const std::vector<int>& remain,
                                                    const std::map<std::string, int>& snp_name_map,
                                                    const std::vector<double>& reference_freq,
                                                    Eigen::MatrixXd& meta_freq,
                                                    const std::vector<std::vector<bool>>& snp_flags,
                                                    int npheno) {
    int nsnp = remain.size();
    std::vector<std::string> afsnps;

    for (int i = 0; i < nsnp; i++) {
        std::string snpbuf = meta_names[remain[i]];
        int refsnp_index = 0;
        double a1_freq = 0.0;
        bool freq_flag = false;
        std::map<std::string, int>::const_iterator iter_ref;
        iter_ref = snp_name_map.find(snpbuf);
        if (iter_ref != snp_name_map.end()) {
            refsnp_index = iter_ref->second;
            a1_freq = reference_freq[refsnp_index] / 2;
            freq_flag = true;
        }

        for (int j = 0; j < npheno; j++) {
            if (!snp_flags[j][remain[i]]) continue;
            if (!std::isnan(meta_freq(remain[i], j))) {
                if (!freq_flag) a1_freq = meta_freq(remain[i], j);
                freq_flag = true;
            }
            meta_freq(remain[i], j) = a1_freq;
        }

        for (int j = 0; (j < npheno) & freq_flag; j++) {
            if (!snp_flags[j][remain[i]]) continue;
            if (std::isnan(meta_freq(remain[i], j)))
                meta_freq(remain[i], j) = a1_freq;
        }

        if (!freq_flag) {
            afsnps.push_back(snpbuf);
        }
    }

    return afsnps;
}

void pc_adjust::restrict_effects(const std::map<std::string, int>& meta_snp_name_map,
                                 const std::vector<std::string>& snp_names,
                                 const std::vector<int>& remain, Eigen::MatrixXd& freq,
                                 Eigen::MatrixXd& beta, Eigen::MatrixXd& se, Eigen::MatrixXd& sample_sizes,
                                 Eigen::VectorXd& bzy, Eigen::VectorXd& bzy_se,
                                 Eigen::VectorXd& bzy_n, int ncovar) {
    int num_remain = remain.size();
    Eigen::MatrixXd freq_tmp(num_remain, 1), beta_tmp(num_remain, ncovar), se_tmp(num_remain, ncovar), n_tmp(num_remain, ncovar);

    bzy.resize(num_remain);
    bzy_se.resize(num_remain);
    bzy_n.resize(num_remain);
    #pragma omp parallel for
    for (int i = 0; i < num_remain; i++) {
        auto iter = meta_snp_name_map.find(snp_names[remain[i]]);
        freq_tmp(i, 0) = freq(iter->second, 1);
        bzy(i) = beta(iter->second, 0);
        bzy_se(i) = se(iter->second, 0);
        bzy_n(i) = sample_sizes(iter->second, 0);
        for (int j = 0; j < ncovar; j++) {
            beta_tmp(i, j) = beta(iter->second, j + 1);
            se_tmp(i, j) = se(iter->second, j + 1);
            n_tmp(i, j) = sample_sizes(iter->second, j + 1);
        }
    }

    freq.resize(num_remain, 1);
    beta.resize(num_remain, ncovar);
    se.resize(num_remain, ncovar);
    sample_sizes.resize(num_remain, ncovar);
    freq = freq_tmp;
    beta = beta_tmp;
    se = se_tmp;
    sample_sizes = n_tmp;
}

double pc_adjust::estimate_sample_size(const std::vector<int>& remain, const Eigen::VectorXd& freq,
                                       const Eigen::VectorXd& beta, const Eigen::VectorXd& se,
                                       Eigen::VectorXd& sample_sizes, double phenotypic_variance) {
    int i = 0, m1 = remain.size(), m2 = sample_sizes.size();

    sample_sizes.resize(m2);
    sample_sizes.setZero(m2);
    for (i = 0; i < m1; i++) {
        double vf = 2 * freq(remain[i]) * (1 - freq(remain[i]));
        // A monomorphic marker has no genetic variance and therefore no
        // sample-size estimate; leaving it at zero keeps the median finite.
        if (vf <= 0.0) continue;
        sample_sizes(remain[i]) = (phenotypic_variance - vf * beta(remain[i]) * beta(remain[i])) / (vf * se(remain[i]) * se(remain[i])) + 1.0;
    }

    Eigen::VectorXd sample_sizes_sorted(sample_sizes);
    std::stable_sort(sample_sizes_sorted.data(), sample_sizes_sorted.data() + m2);
    double n_o = stat_lib::quantile(sample_sizes_sorted, 0.50);

    return n_o;
}

double pc_adjust::estimate_pc_effect(const std::vector<int>& remain, const Eigen::VectorXd& bzy,
                                     const Eigen::VectorXd& bzy_freq, Eigen::VectorXd& bzx,
                                     const Eigen::VectorXd& bzx_freq, const Eigen::VectorXd& bzx_n,
                                     double n_o, int total_marker_count, double eigenvalue) {
    int i = 0, num_remain = remain.size();
    double bxy = 0.0;

    for (i = 0; i < num_remain; i++) {
        double vf1 = 2 * bzx_freq(remain[i]) * (1 - bzx_freq(remain[i]));
        double vf2 = 2 * bzy_freq(remain[i]) * (1 - bzy_freq(remain[i]));
        double b1 = sqrt(vf1) * bzx(remain[i]), b2 = sqrt(vf2) * bzy(remain[i]);
        bxy += b1 * b2 * bzx_n(remain[i]);
        bzx(remain[i]) = b1;
    }
    bxy *= n_o / ((double)total_marker_count * eigenvalue);

    return bxy;
}
