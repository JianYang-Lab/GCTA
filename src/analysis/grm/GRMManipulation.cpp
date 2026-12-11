#include "analysis/grm/GRMManipulation.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

std::vector<std::string> grm_manipulation::correlated_samples(
    const Eigen::MatrixXd& matrix, const std::vector<int>& keep,
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids, double cutoff) {
    std::vector<int> first;
    std::vector<int> second;
    const int num_kept = static_cast<int>(keep.size());
    for (int i = 0; i < num_kept; i++) {
        for (int j = 0; j < i; j++) {
            if (matrix(keep[i], keep[j]) > cutoff) {
                first.push_back(keep[i]);
                second.push_back(keep[j]);
            }
        }
    }

    std::vector<int> unique_ids(first);
    unique_ids.insert(unique_ids.end(), second.begin(), second.end());
    std::stable_sort(unique_ids.begin(), unique_ids.end());
    unique_ids.erase(std::unique(unique_ids.begin(), unique_ids.end()), unique_ids.end());
    std::map<int, int> counts;
    for (int id : unique_ids) {
        const int count = std::count(first.begin(), first.end(), id) +
                          std::count(second.begin(), second.end(), id);
        counts.insert({id, count});
    }

    const int num_correlated = static_cast<int>(first.size());
    for (int i = 0; i < num_correlated; i++) {
        const auto first_count = counts.find(first[i]);
        const auto second_count = counts.find(second[i]);
        if (first_count->second < second_count->second) {
            const int swap_value = first[i];
            first[i] = second[i];
            second[i] = swap_value;
        }
    }

    std::stable_sort(first.begin(), first.end());
    first.erase(std::unique(first.begin(), first.end()), first.end());
    std::vector<std::string> removed;
    for (int id : first) removed.push_back(family_ids[id] + ":" + individual_ids[id]);
    return removed;
}

void grm_manipulation::subset(Eigen::MatrixXd& matrix, const std::vector<int>& keep) {
    const Eigen::MatrixXd original_matrix(matrix);
    matrix.resize(keep.size(), keep.size());
    const int num_kept = static_cast<int>(keep.size());
    for (int i = 0; i < num_kept; i++) {
        for (int j = 0; j <= i; j++) matrix(i, j) = original_matrix(keep[i], keep[j]);
    }
}

void grm_manipulation::subset(Eigen::MatrixXf& matrix, const std::vector<int>& keep) {
    const Eigen::MatrixXf original_matrix(matrix);
    matrix.resize(keep.size(), keep.size());
    const int num_kept = static_cast<int>(keep.size());
    for (int i = 0; i < num_kept; i++) {
        for (int j = 0; j <= i; j++) matrix(i, j) = original_matrix(keep[i], keep[j]);
    }
}

void grm_manipulation::adjust(Eigen::MatrixXd& matrix, const Eigen::MatrixXf& counts,
                              const std::vector<int>& keep, double factor) {
    const int num_indi = keep.size();
    double off_mean = 0.0;
    double diag_mean = 0.0;
    double off_variance = 0.0;
    double diag_variance = 0.0;
    for (int i = 0; i < num_indi; i++) {
        diag_mean += matrix(keep[i], keep[i]);
        for (int j = 0; j < i; j++) off_mean += matrix(keep[i], keep[j]);
    }
    diag_mean /= num_indi;
    off_mean /= 0.5 * num_indi * (num_indi - 1.0);
    for (int i = 0; i < num_indi; i++) {
        double deviation = matrix(keep[i], keep[i]) - diag_mean;
        diag_variance += deviation * deviation;
        for (int j = 0; j < i; j++) {
            deviation = matrix(keep[i], keep[j]) - off_mean;
            off_variance += deviation * deviation;
        }
    }
    diag_variance /= num_indi - 1.0;
    off_variance /= 0.5 * num_indi * (num_indi - 1.0) - 1.0;

    const int num_kept = static_cast<int>(keep.size());
    for (int i = 0; i < num_kept; i++) {
        const double adjustment = 1.0 - (factor + 1.0 / counts(keep[i], keep[i])) / diag_variance;
        if (matrix(keep[i], keep[i]) > 0) {
            matrix(keep[i], keep[i]) = 1.0 + adjustment * (matrix(keep[i], keep[i]) - 1.0);
        }
        for (int j = 0; j < i; j++) {
            if (counts(keep[i], keep[j]) > 0) {
                const double scaled = matrix(keep[i], keep[j]) *
                                      (1.0 - (factor + 1.0 / counts(keep[i], keep[j])) / off_variance);
                // Univariate REML reads only the lower triangle, bivariate
                // REML reads both; keep the matrix symmetric for both.
                matrix(keep[i], keep[j]) = scaled;
                matrix(keep[j], keep[i]) = scaled;
            }
        }
    }
}

void grm_manipulation::dosage_compensate(Eigen::MatrixXd& matrix,
                                         const std::vector<int>& keep,
                                         const std::vector<int>& sex, int mode) {
    double first_scale = 1.0;
    double second_scale = 1.0;
    if (mode == 1) {
        first_scale = 2.0;
        second_scale = std::sqrt(2.0);
    } else if (mode == 0) {
        first_scale = 0.5;
        second_scale = std::sqrt(0.5);
    }

    const int num_kept = static_cast<int>(keep.size());
    for (int i = 0; i < num_kept; i++) {
        for (int j = 0; j <= i; j++) {
            // Positional (i, j) indexing is the reference's behavior (K26);
            // this loop only mirrors the scaled value into the upper triangle.
            const int product = sex[keep[i]] * sex[keep[j]];
            if (product == 1) {
                matrix(i, j) *= first_scale;
                if (j < i) matrix(j, i) *= first_scale;
            } else if (product == 2) {
                matrix(i, j) *= second_scale;
                if (j < i) matrix(j, i) *= second_scale;
            }
        }
    }
}
