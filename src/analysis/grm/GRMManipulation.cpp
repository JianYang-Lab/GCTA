#include "analysis/grm/GRMManipulation.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

std::vector<std::string> GRMManipulation::correlatedSamples(
    const Eigen::MatrixXd& matrix, const std::vector<int>& keep,
    const std::vector<std::string>& familyIds,
    const std::vector<std::string>& individualIds, double cutoff) {
    std::vector<int> first;
    std::vector<int> second;
    const int numKept = static_cast<int>(keep.size());
    for (int i = 0; i < numKept; i++) {
        for (int j = 0; j < i; j++) {
            if (matrix(keep[i], keep[j]) > cutoff) {
                first.push_back(keep[i]);
                second.push_back(keep[j]);
            }
        }
    }

    std::vector<int> uniqueIds(first);
    uniqueIds.insert(uniqueIds.end(), second.begin(), second.end());
    std::stable_sort(uniqueIds.begin(), uniqueIds.end());
    uniqueIds.erase(std::unique(uniqueIds.begin(), uniqueIds.end()), uniqueIds.end());
    std::map<int, int> counts;
    for (int id : uniqueIds) {
        const int count = std::count(first.begin(), first.end(), id) +
                          std::count(second.begin(), second.end(), id);
        counts.insert({id, count});
    }

    const int numCorrelated = static_cast<int>(first.size());
    for (int i = 0; i < numCorrelated; i++) {
        const auto firstCount = counts.find(first[i]);
        const auto secondCount = counts.find(second[i]);
        if (firstCount->second < secondCount->second) {
            const int swap_value = first[i];
            first[i] = second[i];
            second[i] = swap_value;
        }
    }

    std::stable_sort(first.begin(), first.end());
    first.erase(std::unique(first.begin(), first.end()), first.end());
    std::vector<std::string> removed;
    for (int id : first) removed.push_back(familyIds[id] + ":" + individualIds[id]);
    return removed;
}

void GRMManipulation::subset(Eigen::MatrixXd& matrix, const std::vector<int>& keep) {
    const Eigen::MatrixXd original_matrix(matrix);
    matrix.resize(keep.size(), keep.size());
    const int numKept = static_cast<int>(keep.size());
    for (int i = 0; i < numKept; i++) {
        for (int j = 0; j <= i; j++) matrix(i, j) = original_matrix(keep[i], keep[j]);
    }
}

void GRMManipulation::subset(Eigen::MatrixXf& matrix, const std::vector<int>& keep) {
    const Eigen::MatrixXf original_matrix(matrix);
    matrix.resize(keep.size(), keep.size());
    const int numKept = static_cast<int>(keep.size());
    for (int i = 0; i < numKept; i++) {
        for (int j = 0; j <= i; j++) matrix(i, j) = original_matrix(keep[i], keep[j]);
    }
}

void GRMManipulation::adjust(Eigen::MatrixXd& matrix, const Eigen::MatrixXf& counts,
                             const std::vector<int>& keep, double factor) {
    const int numIndi = keep.size();
    double offMean = 0.0;
    double diagMean = 0.0;
    double offVariance = 0.0;
    double diagVariance = 0.0;
    for (int i = 0; i < numIndi; i++) {
        diagMean += matrix(keep[i], keep[i]);
        for (int j = 0; j < i; j++) offMean += matrix(keep[i], keep[j]);
    }
    diagMean /= numIndi;
    offMean /= 0.5 * numIndi * (numIndi - 1.0);
    for (int i = 0; i < numIndi; i++) {
        double deviation = matrix(keep[i], keep[i]) - diagMean;
        diagVariance += deviation * deviation;
        for (int j = 0; j < i; j++) {
            deviation = matrix(keep[i], keep[j]) - offMean;
            offVariance += deviation * deviation;
        }
    }
    diagVariance /= numIndi - 1.0;
    offVariance /= 0.5 * numIndi * (numIndi - 1.0) - 1.0;

    const int numKept = static_cast<int>(keep.size());
    for (int i = 0; i < numKept; i++) {
        const double adjustment = 1.0 - (factor + 1.0 / counts(keep[i], keep[i])) / diagVariance;
        if (matrix(keep[i], keep[i]) > 0) {
            matrix(keep[i], keep[i]) = 1.0 + adjustment * (matrix(keep[i], keep[i]) - 1.0);
        }
        for (int j = 0; j < i; j++) {
            if (counts(keep[i], keep[j]) > 0) {
                matrix(keep[i], keep[j]) *= 1.0 -
                                            (factor + 1.0 / counts(keep[i], keep[j])) / offVariance;
            }
        }
    }
}

void GRMManipulation::dosageCompensate(Eigen::MatrixXd& matrix,
                                       const std::vector<int>& keep,
                                       const std::vector<int>& sex, int mode) {
    double firstScale = 1.0;
    double secondScale = 1.0;
    if (mode == 1) {
        firstScale = 2.0;
        secondScale = std::sqrt(2.0);
    } else if (mode == 0) {
        firstScale = 0.5;
        secondScale = std::sqrt(0.5);
    }

    const int numKept = static_cast<int>(keep.size());
    for (int i = 0; i < numKept; i++) {
        for (int j = 0; j <= i; j++) {
            const int product = sex[keep[i]] * sex[keep[j]];
            if (product == 1) matrix(i, j) *= firstScale;
            else if (product == 2) matrix(i, j) *= secondScale;
        }
    }
}
