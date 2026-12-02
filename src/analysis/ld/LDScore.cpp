#include "analysis/ld/LDScore.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <ostream>
#include <string>
#include <vector>

namespace {

template <typename Scalar>
void accumulateSplit(const LDScore::Input& input, int size, int sizeLimit,
                     Eigen::MatrixXf& genotypes, LDScore::Vector<Scalar>& ssxSqrtInv,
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
        Eigen::MatrixXf rsqSub = genotypes.block(0, points[i], input.sampleCount, subSize).transpose() * genotypes;
        LDScore::Vector<Scalar> rsqSizeSub(subSize), meanSub(subSize);
        LDScore::Vector<Scalar> maxSub = LDScore::Vector<Scalar>::Constant(subSize, -1.0);

        #pragma omp parallel for
        for (int row = 0; row < subSize; row++) {
            const unsigned long rowIndex = row + points[i];
            rsqSizeSub[row] = 0.0;
            meanSub[row] = 0.0;
            for (int k = 0; k < size; k++) {
                if (second) {
                    if (rowIndex <= s1 && k <= s1) continue;
                    if (rowIndex >= s2 && k >= s2) continue;
                }
                if (k == static_cast<int>(rowIndex)) continue;
                rsqSub(row, k) *= ssxSub[row] * ssxSqrtInv[k];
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

LDScore::Partitions LDScore::partition(const Input& input, int windowBp, int windowSnp) {
    const unsigned long numMarker = input.include.size();
    Partitions result;
    result.primary.push_back(0);
    bool chromosomeStart = true;
    for (unsigned long i = 1, j = 0; i < numMarker; i++) {
        if (i == numMarker - 1) {
            if (chromosomeStart ||
                ((input.positions[input.include[i]] - input.positions[input.include[result.primary[j]]] > 0.5 * windowBp) &&
                 (i - result.primary[j] > 0.5 * windowSnp))) {
                result.primary.push_back(numMarker - 1);
            } else {
                result.primary[j - 1] = result.primary[j] = numMarker - 1;
            }
        } else if (input.chromosomes[input.include[i]] != input.chromosomes[input.include[result.primary[j]]] ||
                   input.positions[input.include[i]] - input.positions[input.include[i - 1]] > 1e6) {
            if (chromosomeStart ||
                ((input.positions[input.include[i - 1]] - input.positions[input.include[result.primary[j]]] > 0.5 * windowBp) &&
                 (i - 1 - result.primary[j] > 0.5 * windowSnp))) {
                result.primary.push_back(i - 1);
                j++;
                result.primary.push_back(i);
                j++;
            } else {
                result.primary[j - 1] = i - 1;
                result.primary[j] = i;
            }
            chromosomeStart = true;
        } else if ((input.positions[input.include[i]] - input.positions[input.include[result.primary[j]]] > windowBp) &&
                   (i - result.primary[j] >= static_cast<unsigned long>(windowSnp))) {
            chromosomeStart = false;
            result.primary.push_back(i - 1);
            j++;
            result.primary.push_back(i);
            j++;
        }
    }
    std::stable_sort(result.primary.begin(), result.primary.end());
    result.primary.erase(std::unique(result.primary.begin(), result.primary.end()), result.primary.end());

    for (unsigned long i = 1; i < result.primary.size() && result.primary.size() > 2; i++) {
        if (input.chromosomes[input.include[result.primary[i - 1]]] == input.chromosomes[input.include[result.primary[i]]] &&
            result.primary[i] - result.primary[i - 1] > 1) {
            const int midpoint = (result.primary[i - 1] + result.primary[i]) / 2;
            result.secondary.push_back(midpoint);
            result.secondary.push_back(midpoint + 1);
            result.limits.push_back(result.primary[i]);
            result.limits.push_back(result.primary[i]);
        }
    }
    return result;
}

template <typename Scalar>
void LDScore::accumulate(const Input& input, const std::vector<int>& points,
                         const std::vector<int>& limits, Vector<Scalar>& meanRsq,
                         Vector<Scalar>& snpNum, Vector<Scalar>& maxRsq, bool second,
                         double rsqCutoff, bool dominance) {
    int s1 = 0;
    int s2 = 0;
    const int sizeLimit = 10000;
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

        Vector<Scalar> rsqSize(size), meanSub(size);
        Vector<Scalar> maxSub = Vector<Scalar>::Constant(size, -1.0);
        std::vector<int> markerIndices(size);
        for (int j = points[i], k = 0; j <= points[i + 1]; j++, k++) markerIndices[k] = j;
        Eigen::MatrixXf genotypes = input.readMatrix(markerIndices, dominance);
        Vector<Scalar> ssxSqrtInv(size);
        for (int j = 0; j < size; j++) {
            ssxSqrtInv[j] = genotypes.col(j).squaredNorm();
            if (ssxSqrtInv[j] < 1.0e-30) ssxSqrtInv[j] = 0.0;
            else ssxSqrtInv[j] = 1.0 / std::sqrt(ssxSqrtInv[j]);
        }

        if (size > sizeLimit) {
            accumulateSplit(input, size, sizeLimit, genotypes, ssxSqrtInv, rsqCutoff,
                            rsqSize, meanSub, maxSub, s1, s2, second);
        } else {
            Eigen::MatrixXf rsqSub = genotypes.transpose() * genotypes;
            #pragma omp parallel for
            for (int j = 0; j < size; j++) {
                rsqSize[j] = 0.0;
                meanSub[j] = 0.0;
                for (int k = 0; k < size; k++) {
                    if (second) {
                        if (j <= s1 && k <= s1) continue;
                        if (j >= s2 && k >= s2) continue;
                    }
                    if (k == j) continue;
                    rsqSub(j, k) *= ssxSqrtInv[j] * ssxSqrtInv[k];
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
                    meanRsq[k] = (meanRsq[k] * snpNum[k] + meanSub[j] * rsqSize[j]) / (snpNum[k] + rsqSize[j]);
                    snpNum[k] += rsqSize[j];
                    if (maxRsq[k] < maxSub[j]) maxRsq[k] = maxSub[j];
                }
            } else {
                meanRsq[k] = meanSub[j];
                snpNum[k] = rsqSize[j];
                maxRsq[k] = maxSub[j];
            }
        }
    }
}

template <typename Scalar>
void LDScore::write(const Input& input, int windowSize, double rsqCutoff, bool dominance,
                    const std::vector<std::string>& snpNames, const std::vector<double>& mu,
                    const std::string& outputPrefix) {
    const int numMarker = input.include.size();
    LOGGER << "\nCalculating LD score for SNPs (block size of " << windowSize / 1000
           << "Kb with an overlap of " << windowSize / 2000 << "Kb between blocks); LD rsq threshold = "
           << rsqCutoff << ") ... " << std::endl;
    if (dominance) LOGGER << "(SNP genotypes are coded for dominance effects)" << std::endl;
    if (input.adjust) LOGGER << "LD rsq will be adjusted for chance correlation, i.e. rsq_adj = rsq - (1 - rsq) / (n -2)." << std::endl;
    const Partitions partitions = partition(input, windowSize);

    Vector<Scalar> meanRsq = Vector<Scalar>::Zero(numMarker);
    Vector<Scalar> snpNum = Vector<Scalar>::Zero(numMarker);
    Vector<Scalar> maxRsq = Vector<Scalar>::Zero(numMarker);
    accumulate(input, partitions.primary, partitions.limits, meanRsq, snpNum, maxRsq, false, rsqCutoff, dominance);
    if (partitions.secondary.size() > 1) {
        accumulate(input, partitions.secondary, partitions.limits, meanRsq, snpNum, maxRsq, true, rsqCutoff, dominance);
    }

    const std::string filename = outputPrefix + (dominance ? ".d.score.ld" : ".score.ld");
    std::ofstream output(filename.data());
    output << "SNP chr bp MAF mean_rsq snp_num max_rsq ldscore" << std::endl;
    for (int i = 0; i < numMarker; i++) {
        output << snpNames[input.include[i]] << " " << input.chromosomes[input.include[i]] << " "
               << input.positions[input.include[i]] << " ";
        double maf = 0.5 * mu[input.include[i]];
        if (maf > 0.5) maf = 1.0 - maf;
        const double ldscore = 1.0 + meanRsq[i] * snpNum[i];
        output << maf << " " << meanRsq[i] << " " << snpNum[i] << " " << maxRsq[i] << " " << ldscore << "\n";
    }
    output << std::endl;
    LOGGER << "LD score for " << numMarker << " SNPs have been saved in the file [" + filename + "]." << std::endl;
}

template void LDScore::accumulate<float>(const Input&, const std::vector<int>&,
                                         const std::vector<int>&, Vector<float>&, Vector<float>&, Vector<float>&, bool, double, bool);
template void LDScore::accumulate<double>(const Input&, const std::vector<int>&,
                                          const std::vector<int>&, Vector<double>&, Vector<double>&, Vector<double>&, bool, double, bool);
template void LDScore::write<float>(const Input&, int, double, bool,
                                    const std::vector<std::string>&, const std::vector<double>&, const std::string&);
template void LDScore::write<double>(const Input&, int, double, bool,
                                     const std::vector<std::string>&, const std::vector<double>&, const std::string&);
