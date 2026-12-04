#include "analysis/ld/LDSearch.h"

#include "analysis/fastgwa/LinearRegression.h"
#include "analysis/stat/StatLib.h"

#include "infra/Logger.h"

#include <algorithm>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <vector>

ld_search::Result ld_search::estimate(const Input& input) {
    const int target_count = input.targets_.size();
    Result result;
    result.snp_.resize(target_count);
    result.correlations_.resize(target_count);
    result.r2_.resize(target_count);
    result.md_r2_.resize(target_count);
    result.max_r2_.resize(target_count);
    result.max_r2_snp_.resize(target_count);
    result.d_l_.resize(target_count);
    result.d_r_.resize(target_count);
    result.snp_count_.resize(target_count);
    result.left_snp_.resize(target_count);
    result.right_snp_.resize(target_count);

    std::map<int, int> target_map;
    for (int i = 0; i < target_count; i++) target_map.insert({input.include_[input.targets_[i]], i});
    LOGGER << "Parameters used to search for SNPs in LD with the given SNPs: window size="
           << static_cast<int>(input.window_size_ * 0.001) << "Kb, significant level=" << input.alpha_ << std::endl;

    for (int i = 0; i < target_count; i++) {
        std::vector<int> indices;
        std::vector<double> r_squared_values;
        std::vector<double> r_values;
        int max_left = input.targets_[i];
        int max_right = input.targets_[i];
        int left = input.targets_[i];
        int right = input.targets_[i];
        std::vector<double> target_genotypes;
        input.read_genotype_(left, target_genotypes);
        if (input.include_self_) {
            indices.push_back(left);
            r_squared_values.push_back(1.0);
            r_values.push_back(1.0);
        }

        while (true) {
            if (right == static_cast<int>(input.include_.size()) - 1) break;
            if (input.chromosomes_[input.include_[right]] != input.chromosomes_[input.include_[right + 1]]) break;
            if (input.positions_[input.include_[right + 1]] - input.positions_[input.include_[input.targets_[i]]] > input.window_size_) break;
            right++;
            if (target_map.find(input.include_[right]) != target_map.end()) continue;
            std::vector<double> neighbor_genotypes;
            input.read_genotype_(right, neighbor_genotypes);
            std::vector<double> fit;
            linear_regression::fit(target_genotypes, neighbor_genotypes, fit, false);
            if (fit[2] < input.alpha_) {
                max_right = right;
                indices.push_back(right);
                r_squared_values.push_back(fit[3]);
                r_values.push_back(fit[4]);
            }
        }

        while (true) {
            if (left == 0) break;
            if (input.chromosomes_[input.include_[left]] != input.chromosomes_[input.include_[left - 1]]) break;
            if (input.positions_[input.include_[input.targets_[i]]] - input.positions_[input.include_[left - 1]] > input.window_size_) break;
            left--;
            if (target_map.find(input.include_[left]) != target_map.end()) continue;
            std::vector<double> neighbor_genotypes;
            input.read_genotype_(left, neighbor_genotypes);
            std::vector<double> fit;
            linear_regression::fit(target_genotypes, neighbor_genotypes, fit, false);
            if (fit[2] < input.alpha_) {
                max_left = left;
                indices.insert(indices.begin(), left);
                r_squared_values.insert(r_squared_values.begin(), fit[3]);
                r_values.insert(r_values.begin(), fit[4]);
            }
        }

        if (indices.empty()) {
            result.snp_count_[i] = 0;
            result.d_l_[i] = 0;
            result.d_r_[i] = 0;
            result.left_snp_[i] = "NA";
            result.right_snp_[i] = "NA";
            result.correlations_[i].push_back(0.0);
            result.snp_[i].emplace_back("NA");
            result.r2_[i] = 0.0;
            result.md_r2_[i] = 0.0;
            result.max_r2_[i] = 0.0;
            result.max_r2_snp_[i] = "NA";
        } else {
            result.snp_count_[i] = indices.size();
            result.d_l_[i] = input.positions_[input.include_[input.targets_[i]]] - input.positions_[input.include_[max_left]];
            result.d_r_[i] = input.positions_[input.include_[max_right]] - input.positions_[input.include_[input.targets_[i]]];
            result.left_snp_[i] = input.snp_names_[input.include_[max_left]];
            result.right_snp_[i] = input.snp_names_[input.include_[max_right]];
            for (int j = 0; j < result.snp_count_[i]; j++) {
                result.correlations_[i].push_back(r_values[j]);
                result.snp_[i].push_back(input.snp_names_[input.include_[indices[j]]]);
            }
            result.r2_[i] = stat_lib::mean(r_squared_values);
            result.md_r2_[i] = stat_lib::median(r_squared_values);
            const int max_index = std::max_element(r_squared_values.begin(), r_squared_values.end()) - r_squared_values.begin();
            result.max_r2_[i] = r_squared_values[max_index];
            result.max_r2_snp_[i] = result.snp_[i][max_index];
        }
        LOGGER << i + 1 << " of " << target_count << " target SNPs.\r";
    }
    return result;
}

void ld_search::write_blocks(const Input& input, const std::vector<double>& mu,
                             const std::string& output_prefix) {
    const Result result = estimate(input);
    const int target_count = input.targets_.size();

    std::string filename = output_prefix + ".rsq.ld";
    std::ofstream summary(filename);
    if (!summary) LOGGER.e(0, "cannot open the file [" + filename + "] to save result!");
    summary << "target_SNP\tfreq\tL_region\tR_region\tL_snp\tR_snp\tnSNPs\tmean_rsq\tmedian_rsq\tmax_rsq\tmax_rsq_snp" << std::endl;
    for (int i = 0; i < target_count; i++) {
        summary << input.snp_names_[input.include_[input.targets_[i]]] << "\t"
                << 0.5 * mu[input.include_[input.targets_[i]]] << "\t"
                << result.d_l_[i] << "\t" << result.d_r_[i] << "\t"
                << result.left_snp_[i] << "\t" << result.right_snp_[i] << "\t"
                << result.snp_count_[i] << "\t" << result.r2_[i] << "\t" << result.md_r2_[i] << "\t"
                << result.max_r2_[i] << "\t" << result.max_r2_snp_[i] << std::endl;
    }
    summary.close();

    filename = output_prefix + ".r.ld";
    std::ofstream correlations(filename);
    if (!correlations) LOGGER.e(0, "cannot open the file [" + filename + "] to save result.");
    for (int i = 0; i < target_count; i++) {
        for (double value : result.correlations_[i]) correlations << value << " ";
        correlations << std::endl;
    }
    correlations.close();

    filename = output_prefix + ".snp.ld";
    std::ofstream snps(filename);
    if (!snps) LOGGER.e(0, "cannot open the file [" + filename + "] to save result.");
    for (int i = 0; i < target_count; i++) {
        for (const auto& name : result.snp_[i]) snps << name << " ";
        snps << std::endl;
    }
    snps.close();
    LOGGER << "Results have been saved in [" + output_prefix + ".rsq.ld]" + ", [" + output_prefix + ".r.ld]" + " and [" + output_prefix + ".snp.ld].\n"
           << std::endl;
}
