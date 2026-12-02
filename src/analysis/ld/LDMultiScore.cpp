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
void accumulateSplit(const LDScore::Input& input, int size, int sizeLimit,
                     Eigen::MatrixXf& genotypes, Eigen::MatrixXf& setGenotypes,
                     const std::vector<int>& used, LDScore::Vector<Scalar>& ssxSqrtInv,
                     double rsqCutoff, LDScore::Vector<Scalar>& rsqSize,
                     LDScore::Vector<Scalar>& meanRsqSub, LDScore::Vector<Scalar>& maxRsqSub,
                     int s1, int s2, bool second) {
    int j = 0;
    std::vector<int> points;
    points.push_back(0);
    for (int i = sizeLimit; i < size - sizeLimit; i += sizeLimit) {
        points.push_back(i - 1);
        points.push_back(i);
        j = i;
    }
    j = (size - j) / 2 + j;
    points.push_back(j - 1);
    points.push_back(j);
    points.push_back(size - 1);

    for (int i = 0; i < static_cast<int>(points.size()) - 1; i++) {
        const int subSize = points[i + 1] - points[i] + 1;
        if (subSize < 3) continue;

        LDScore::Vector<Scalar> ssxSub = ssxSqrtInv.segment(points[i], subSize);
        Eigen::MatrixXf rsqSub = genotypes.block(0, points[i], input.sampleCount, subSize).transpose() * setGenotypes;
        LDScore::Vector<Scalar> rsqSizeSub = LDScore::Vector<Scalar>::Zero(subSize);
        LDScore::Vector<Scalar> meanSub = LDScore::Vector<Scalar>::Zero(subSize);
        LDScore::Vector<Scalar> maxSub = LDScore::Vector<Scalar>::Constant(subSize, -1.0);

        #pragma omp parallel for
        for (int row = 0; row < subSize; row++) {
            const unsigned long rowIndex = row + points[i];
            rsqSizeSub[row] = 0.0;
            meanSub[row] = 0.0;
            for (int k = 0; k < static_cast<int>(used.size()); k++) {
                const int colIndex = used[k];
                if (second) {
                    if (rowIndex <= s1 && colIndex <= s1) continue;
                    if (rowIndex >= s2 && colIndex >= s2) continue;
                }
                if (colIndex == static_cast<int>(rowIndex)) continue;
                rsqSub(row, k) *= ssxSub[row] * ssxSqrtInv[colIndex];
                rsqSub(row, k) = rsqSub(row, k) * rsqSub(row, k);
                if (rsqSub(row, k) >= rsqCutoff) {
                    if (input.adjust) meanSub[row] += rsqSub(row, k) - (1.0 - rsqSub(row, k)) / (input.sampleCount - 2.0);
                    else meanSub[row] += rsqSub(row, k);
                    rsqSizeSub[row] += 1.0;
                }
                if (rsqSub(row, k) > maxSub[row]) maxSub[row] = rsqSub(row, k);
            }
            if (rsqSizeSub[row] > 0.0) meanSub[row] /= rsqSizeSub[row];
        }

        for (int row = 0, k = points[i]; row < subSize; row++, k++) {
            meanRsqSub[k] = meanSub[row];
            rsqSize[k] = rsqSizeSub[row];
            maxRsqSub[k] = maxSub[row];
        }
    }
}

} // namespace

LDMultiScore::Membership LDMultiScore::membership(
    const std::vector<std::string>& snpNames, const std::vector<int>& include,
    const std::vector<std::vector<std::string>>& setNames) {
    Membership result;
    result.setFlags.assign(setNames.size(), std::vector<bool>(include.size(), false));
    result.matchCounts.assign(setNames.size(), 0);

    // Insertion keeps the first include column when SNP names are duplicated.
    std::map<std::string, int> snpMap;
    for (int i = 0; i < static_cast<int>(include.size()); i++) {
        snpMap.insert(std::make_pair(snpNames[include[i]], i));
    }
    const auto end = snpMap.end();
    for (int i = 0; i < static_cast<int>(setNames.size()); i++) {
        for (int j = 0; j < static_cast<int>(setNames[i].size()); j++) {
            const auto found = snpMap.find(setNames[i][j]);
            if (found == end) continue;
            result.setFlags[i][found->second] = true;
            result.matchCounts[i]++;
        }
    }
    return result;
}

template <typename Scalar>
void LDMultiScore::accumulate(const LDScore::Input& input, const std::vector<int>& points,
                              const std::vector<int>& limits,
                              const std::vector<std::vector<bool>>& setFlags,
                              std::vector<LDScore::Vector<Scalar>>& meanRsq,
                              std::vector<LDScore::Vector<Scalar>>& snpNum,
                              std::vector<LDScore::Vector<Scalar>>& maxRsq, bool second,
                              double rsqCutoff, bool dominance) {
    int s1 = 0;
    int s2 = 0;
    const int sizeLimit = 10000;
    const int setCount = setFlags.size();
    for (int i = 0; i < static_cast<int>(points.size()) - 1; i++) {
        if (input.chromosomes[input.include[points[i]]] != input.chromosomes[input.include[points[i + 1]]]) continue;
        const int size = points[i + 1] - points[i] + 1;
        if (size < 3) continue;
        if (second) {
            s1 = limits[i] - points[i];
            s2 = s1 + 1;
        } else {
            s1 = 0;
            s2 = size - 1;
        }

        std::vector<int> markerIndices(size);
        for (int j = points[i], k = 0; j <= points[i + 1]; j++, k++) markerIndices[k] = j;
        Eigen::MatrixXf genotypes = input.readMatrix(markerIndices, dominance);
        LDScore::Vector<Scalar> ssxSqrtInv(size);
        for (int j = 0; j < size; j++) {
            ssxSqrtInv[j] = genotypes.col(j).squaredNorm();
            if (ssxSqrtInv[j] < 1.0e-30) ssxSqrtInv[j] = 0.0;
            else ssxSqrtInv[j] = 1.0 / std::sqrt(ssxSqrtInv[j]);
        }

        for (int setIndex = 0; setIndex < setCount; setIndex++) {
            std::vector<int> used;
            std::vector<bool> setFlagSub(size);
            for (int j = 0, k = points[i]; j < size; j++, k++) {
                if (setFlags[setIndex][k]) {
                    used.push_back(j);
                    setFlagSub[j] = true;
                } else {
                    setFlagSub[j] = false;
                }
            }

            const int setSize = used.size();
            if (setSize < 1) continue;
            Eigen::MatrixXf setGenotypes(input.sampleCount, setSize);
            for (int j = 0; j < setSize; j++) setGenotypes.col(j) = genotypes.col(used[j]);

            LDScore::Vector<Scalar> rsqSize = LDScore::Vector<Scalar>::Zero(size);
            LDScore::Vector<Scalar> meanSub = LDScore::Vector<Scalar>::Zero(size);
            LDScore::Vector<Scalar> maxSub = LDScore::Vector<Scalar>::Constant(size, -1.0);
            if (size > sizeLimit) {
                accumulateSplit(input, size, sizeLimit, genotypes, setGenotypes, used, ssxSqrtInv,
                                rsqCutoff, rsqSize, meanSub, maxSub, s1, s2, second);
            } else {
                Eigen::MatrixXf rsqSub = genotypes.transpose() * setGenotypes;
                #pragma omp parallel for
                for (int j = 0; j < size; j++) {
                    rsqSize[j] = 0.0;
                    meanSub[j] = 0.0;
                    for (int k = 0; k < setSize; k++) {
                        const int colIndex = used[k];
                        if (second) {
                            if (j <= s1 && colIndex <= s1) continue;
                            if (j >= s2 && colIndex >= s2) continue;
                        }
                        if (colIndex == j) continue;
                        rsqSub(j, k) *= ssxSqrtInv[j] * ssxSqrtInv[colIndex];
                        rsqSub(j, k) = rsqSub(j, k) * rsqSub(j, k);
                        if (rsqSub(j, k) >= rsqCutoff) {
                            if (input.adjust) meanSub[j] += rsqSub(j, k) - (1.0 - rsqSub(j, k)) / (input.sampleCount - 2.0);
                            else meanSub[j] += rsqSub(j, k);
                            rsqSize[j] += 1.0;
                        }
                        if (rsqSub(j, k) > maxSub[j]) maxSub[j] = rsqSub(j, k);
                    }
                    if (rsqSize[j] > 0.0) meanSub[j] /= rsqSize[j];
                }
            }

            for (int j = 0, k = points[i]; j < size; j++, k++) {
                if (second) {
                    if (rsqSize[j] > 0.0) {
                        meanRsq[setIndex][k] = (meanRsq[setIndex][k] * snpNum[setIndex][k] + meanSub[j] * rsqSize[j]) /
                                               (snpNum[setIndex][k] + rsqSize[j]);
                        snpNum[setIndex][k] += rsqSize[j];
                        if (maxRsq[setIndex][k] < maxSub[j]) maxRsq[setIndex][k] = maxSub[j];
                    }
                } else {
                    meanRsq[setIndex][k] = meanSub[j];
                    snpNum[setIndex][k] = rsqSize[j];
                    maxRsq[setIndex][k] = maxSub[j];
                }
            }
        }
    }
}

template <typename Scalar>
void LDMultiScore::write(const LDScore::Input& input, int windowSize, double rsqCutoff, bool dominance,
                         const std::vector<std::vector<bool>>& setFlags,
                         const std::vector<std::string>& snpNames, const std::vector<double>& mu,
                         const std::string& outputPrefix) {
    const int numMarker = input.include.size();
    const int setCount = setFlags.size();
    LOGGER << "\nCalculating multi-component LD score for SNPs (block size of " << windowSize / 1000
           << "Kb with an overlap of " << windowSize / 2000 << "Kb between blocks); LD rsq threshold = "
           << rsqCutoff << ") ... " << std::endl;
    if (dominance) LOGGER << "(SNP genotypes are coded for dominance effects)" << std::endl;
    if (input.adjust) LOGGER << "LD rsq will be adjusted for chance correlation, i.e. rsq_adj = rsq - (1 - rsq) / (n -2)." << std::endl;
    const LDScore::Partitions partitions = LDScore::partition(input, windowSize);

    std::vector<LDScore::Vector<Scalar>> meanRsq(setCount), snpNum(setCount), maxRsq(setCount);
    for (int i = 0; i < setCount; i++) {
        meanRsq[i] = LDScore::Vector<Scalar>::Zero(numMarker);
        snpNum[i] = LDScore::Vector<Scalar>::Zero(numMarker);
        maxRsq[i] = LDScore::Vector<Scalar>::Zero(numMarker);
    }
    accumulate(input, partitions.primary, partitions.limits, setFlags, meanRsq, snpNum, maxRsq, false, rsqCutoff, dominance);
    if (partitions.secondary.size() > 1) {
        accumulate(input, partitions.secondary, partitions.limits, setFlags, meanRsq, snpNum, maxRsq, true, rsqCutoff, dominance);
    }

    const std::string filename = outputPrefix + (dominance ? ".d.multi_score.ld" : ".multi_score.ld");
    std::ofstream output(filename.data());
    output << "SNP chr bp MAF";
    for (int j = 0; j < setCount; j++) {
        output << " mean_rsq_" << j + 1 << " snp_num_" << j + 1 << " max_rsq" << j + 1 << " ldscore" << j + 1;
    }
    output << std::endl;
    double ldscore = 0.0;
    for (int i = 0; i < numMarker; i++) {
        output << snpNames[input.include[i]] << " " << input.chromosomes[input.include[i]] << " "
               << input.positions[input.include[i]] << " ";
        double maf = 0.5 * mu[input.include[i]];
        if (maf > 0.5) maf = 1.0 - maf;
        output << maf;
        for (int j = 0; j < setCount; j++) {
            ldscore = 1.0 + meanRsq[j][i] * snpNum[j][i];
            output << " " << meanRsq[j][i] << " " << snpNum[j][i] << " " << maxRsq[j][i];
        }
        output << std::endl;
    }
    output << std::endl;
    LOGGER << "LD score for " << numMarker << " SNPs have been saved in the file [" + filename + "]." << std::endl;
}

template void LDMultiScore::accumulate<float>(const LDScore::Input&, const std::vector<int>&,
                                              const std::vector<int>&, const std::vector<std::vector<bool>>&,
                                              std::vector<LDScore::Vector<float>>&, std::vector<LDScore::Vector<float>>&,
                                              std::vector<LDScore::Vector<float>>&, bool, double, bool);
template void LDMultiScore::accumulate<double>(const LDScore::Input&, const std::vector<int>&,
                                               const std::vector<int>&, const std::vector<std::vector<bool>>&,
                                               std::vector<LDScore::Vector<double>>&, std::vector<LDScore::Vector<double>>&,
                                               std::vector<LDScore::Vector<double>>&, bool, double, bool);
template void LDMultiScore::write<float>(const LDScore::Input&, int, double, bool,
                                         const std::vector<std::vector<bool>>&, const std::vector<std::string>&,
                                         const std::vector<double>&, const std::string&);
template void LDMultiScore::write<double>(const LDScore::Input&, int, double, bool,
                                          const std::vector<std::vector<bool>>&, const std::vector<std::string>&,
                                          const std::vector<double>&, const std::string&);
