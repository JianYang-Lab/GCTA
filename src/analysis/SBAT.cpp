#include "infra/cpu.h"

#include "analysis/SBAT.h"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

std::vector<int> SBAT::removeCorrelated(const Eigen::MatrixXf &correlation, double cutoff) {
    const int m = correlation.rows();
    std::vector<int> first;
    std::vector<int> second;
    for(int i = 0; i < m; i++) {
        for(int j = 0; j < i; j++) {
            if(std::fabs(correlation(i, j)) > cutoff) {
                first.push_back(i);
                second.push_back(j);
            }
        }
    }

    std::vector<int> uniqueIds(first);
    uniqueIds.insert(uniqueIds.end(), second.begin(), second.end());
    std::stable_sort(uniqueIds.begin(), uniqueIds.end());
    uniqueIds.erase(std::unique(uniqueIds.begin(), uniqueIds.end()), uniqueIds.end());
    std::map<int, int> counts;
    for(int i = 0; i < static_cast<int>(uniqueIds.size()); i++) {
        const int count = std::count(first.begin(), first.end(), uniqueIds[i]) +
            std::count(second.begin(), second.end(), uniqueIds[i]);
        counts.insert({uniqueIds[i], count});
    }

    for(int i = 0; i < static_cast<int>(first.size()); i++) {
        const auto firstCount = counts.find(first[i]);
        const auto secondCount = counts.find(second[i]);
        if(firstCount->second < secondCount->second) {
            const int buffer = first[i];
            first[i] = second[i];
            second[i] = buffer;
        }
    }
    std::stable_sort(first.begin(), first.end());
    first.erase(std::unique(first.begin(), first.end()), first.end());
    return first;
}

SBAT::Result SBAT::calculateLambda(const Eigen::MatrixXf &genotypes, double cutoff) {
    const int m = genotypes.cols();
    Eigen::VectorXd sumSquares(m);
    for(int j = 0; j < m; j++) sumSquares[j] = genotypes.col(j).dot(genotypes.col(j));

    Eigen::MatrixXf correlation = genotypes.transpose() * genotypes;
    #pragma omp parallel for
    for(int i = 0; i < m; i++) {
        for(int j = 0; j < m; j++) {
            const double scale = std::sqrt(sumSquares[i] * sumSquares[j]);
            if(scale > 0.0) correlation(i, j) /= scale;
            else correlation(i, j) = 0.0;
        }
    }

    Result result;
    result.correlation = correlation;
    std::vector<int> removed;
    if(cutoff < 1.0) removed = removeCorrelated(correlation, cutoff);
    int alternate = 0;
    for(int i = 0; i < m; i++) {
        if(removed.empty()) result.subset.push_back(i);
        else {
            if(removed[alternate] == i) alternate++;
            else result.subset.push_back(i);
        }
    }
    result.count = result.subset.size();
    if(result.subset.size() < correlation.size()) {
        Eigen::MatrixXf reduced(result.subset.size(), result.subset.size());
        for(int i = 0; i < static_cast<int>(result.subset.size()); i++) {
            for(int j = 0; j < static_cast<int>(result.subset.size()); j++) {
                reduced(i, j) = correlation(result.subset[i], result.subset[j]);
            }
        }
        correlation = reduced;
    }

    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solver(correlation);
    result.eigenvalues = solver.eigenvalues().cast<double>();
    return result;
}
