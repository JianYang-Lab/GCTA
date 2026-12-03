#include "infra/numeric_backend.h"

#include "analysis/ld/LDMax.h"

#include "analysis/ld/LDScore.h"

#include "infra/Logger.h"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <ostream>
#include <string>
#include <vector>

LDMax::Partitions LDMax::partition(const LDScore::Input& input, int windowBp, int windowSnp) {
    const unsigned long numMarker = input.include.size();
    Partitions result;
    result.primary.push_back(0);
    for (unsigned long i = 1, j = 0; i < numMarker; i++) {
        if (i == numMarker - 1) {
            result.primary.push_back(numMarker - 1);
        } else if (input.chromosomes[input.include[i]] != input.chromosomes[input.include[result.primary[j]]] ||
                   input.positions[input.include[i]] - input.positions[input.include[i - 1]] > 1e6) {
            result.primary.push_back(i - 1);
            j++;
            result.primary.push_back(i);
            j++;
        } else if ((input.positions[input.include[i]] - input.positions[input.include[result.primary[j]]] > windowBp) ||
                   (i - result.primary[j] >= static_cast<unsigned long>(windowSnp))) {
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
void LDMax::accumulate(const LDScore::Input& input, const std::vector<int>& points,
                       LDScore::Vector<Scalar>& multiRsq, LDScore::Vector<Scalar>& multiRsqAdj,
                       LDScore::Vector<Scalar>& maxRsq, std::vector<int>& maxPos,
                       double rsqCutoff, bool dominance) {
    for (int i = 0; i < static_cast<int>(points.size()) - 1; i++) {
        if (input.chromosomes[input.include[points[i]]] != input.chromosomes[input.include[points[i + 1]]]) continue;
        const int size = points[i + 1] - points[i] + 1;
        if (size < 3) continue;

        std::vector<int> markerIndices(size);
        for (int j = points[i], k = 0; j <= points[i + 1]; j++, k++) markerIndices[k] = j;
        Eigen::MatrixXf genotypes = input.readMatrix(markerIndices, dominance);
        LDScore::Vector<Scalar> ssxSqrtInv(size);
        for (int j = 0; j < size; j++) {
            ssxSqrtInv[j] = genotypes.col(j).squaredNorm();
            if (ssxSqrtInv[j] < 1.0e-30) ssxSqrtInv[j] = 0.0;
            else ssxSqrtInv[j] = 1.0 / std::sqrt(ssxSqrtInv[j]);
        }

        Eigen::MatrixXf rsqSub = genotypes.transpose() * genotypes;
        #pragma omp parallel for
        for (int j = 0; j < size; j++) {
            rsqSub(j, j) = 1.0;
            for (int k = j + 1; k < size; k++) {
                rsqSub(j, k) *= ssxSqrtInv[j] * ssxSqrtInv[k];
                rsqSub(k, j) = rsqSub(j, k);
            }
        }

        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> pca(rsqSub);
        Eigen::VectorXf inverseEigenvalues = pca.eigenvalues();
        double effective = 0.0;
        for (int j = 0; j < size; j++) {
            if (inverseEigenvalues(j) < 1e-5) inverseEigenvalues(j) = 0.0;
            else {
                inverseEigenvalues(j) = 1.0 / inverseEigenvalues(j);
                effective++;
            }
        }

        LOGGER << "size = " << size << "; eff_m = " << effective << std::endl;
        Eigen::MatrixXf inverse = pca.eigenvectors() * inverseEigenvalues.asDiagonal() * pca.eigenvectors().transpose();
        inverse = inverse.array();
        Eigen::VectorXf qDiagonal(size);
        for (int j = 0; j < size; j++) qDiagonal(j) = inverse.col(j).dot(rsqSub.row(j).transpose());
        Eigen::VectorXf multi(size);
        for (int j = 0; j < size; j++) {
            if (std::fabs(qDiagonal[j] - 1.0) < 0.01) multi[j] = 1.0 - 1.0 / inverse(j, j);
            else multi[j] = 1.0;
            if (multi[j] > 1.0) multi[j] = 1.0;
        }
        const Eigen::VectorXf multiAdjusted = multi.array() -
                                              (1.0 - multi.array()) * (effective / (static_cast<double>(input.sampleCount) - effective - 1.0));

        rsqSub.diagonal() = Eigen::VectorXf::Zero(size);
        rsqSub = rsqSub.array() * rsqSub.array();
        Eigen::VectorXf maximum(size);
        std::vector<int> maximumPositions(size);
        Eigen::VectorXf::Index maximumPosition;
        for (int j = 0; j < size; j++) {
            rsqSub.col(j).maxCoeff(&maximumPosition);
            maximumPositions[j] = static_cast<int>(maximumPosition);
            maximum[j] = rsqSub.col(j)[maximumPositions[j]];
            if (multi[j] < maximum[j]) multi[j] = maximum[j];
        }

        for (int j = 0, k = points[i]; j < size; j++, k++) {
            if (multiRsqAdj[k] <= multiAdjusted[j]) {
                multiRsq[k] = multi[j];
                multiRsqAdj[k] = multiAdjusted[j];
            }
            if (maxRsq[k] < maximum[j]) {
                maxRsq[k] = maximum[j];
                maxPos[k] = maximumPositions[j] + points[i];
            }
        }
    }
}

template <typename Scalar>
void LDMax::write(const LDScore::Input& input, int windowSize, double rsqCutoff, bool dominance,
                  const std::vector<std::string>& snpNames, const std::vector<double>& mu,
                  const std::string& outputPrefix) {
    const int numMarker = input.include.size();
    const int maxSize = 0.3 * input.sampleCount;
    LOGGER << "Calculating maximum LD rsq between SNPs (block size of " << windowSize / 1000
           << "Kb with an overlap of " << windowSize / 2000 << "Kb between blocks; LD rsq threshold = "
           << rsqCutoff << ") ... " << std::endl;
    LOGGER << "(Maximum number of SNPs allowed in a block = " << maxSize << " due to computational limitation)" << std::endl;
    if (dominance) LOGGER << "(SNP genotypes are coded for dominance effects)" << std::endl;

    const Partitions partitions = LDMax::partition(input, windowSize, maxSize);
    LDScore::Vector<Scalar> multiRsq = LDScore::Vector<Scalar>::Constant(numMarker, -1.0);
    LDScore::Vector<Scalar> maxRsq = LDScore::Vector<Scalar>::Constant(numMarker, -999.0);
    LDScore::Vector<Scalar> multiRsqAdj = LDScore::Vector<Scalar>::Constant(numMarker, -999.0);
    std::vector<int> maxPos(numMarker);
    accumulate(input, partitions.primary, multiRsq, multiRsqAdj, maxRsq, maxPos, rsqCutoff, dominance);
    if (partitions.secondary.size() > 1) {
        accumulate(input, partitions.secondary, multiRsq, multiRsqAdj, maxRsq, maxPos, rsqCutoff, dominance);
    }

    const std::string filename = outputPrefix + (dominance ? ".d.max_rsq.ld" : ".max_rsq.ld");
    std::ofstream output(filename.data());
    output << "SNP freq max_rsq max_snp multi_rsq multi_rsq_adj" << std::endl;
    for (int i = 0; i < numMarker; i++) {
        if (maxRsq[i] > 0.0 || multiRsq[i] > -998.0) {
            output << snpNames[input.include[i]] << " " << 0.5 * mu[input.include[i]] << " "
                   << maxRsq[i] << " " << snpNames[input.include[maxPos[i]]] << " "
                   << multiRsq[i] << " " << multiRsqAdj[i] << std::endl;
        } else {
            output << snpNames[input.include[i]] << " " << 0.5 * mu[input.include[i]] << " NA NA NA NA" << std::endl;
        }
    }
    output << std::endl;
    LOGGER << "Maximum LD rsq for " << numMarker << " SNPs have been saved in the file [" + filename + "]." << std::endl;
}

template void LDMax::accumulate<float>(const LDScore::Input&, const std::vector<int>&,
                                       LDScore::Vector<float>&, LDScore::Vector<float>&, LDScore::Vector<float>&,
                                       std::vector<int>&, double, bool);
template void LDMax::accumulate<double>(const LDScore::Input&, const std::vector<int>&,
                                        LDScore::Vector<double>&, LDScore::Vector<double>&, LDScore::Vector<double>&,
                                        std::vector<int>&, double, bool);
template void LDMax::write<float>(const LDScore::Input&, int, double, bool,
                                  const std::vector<std::string>&, const std::vector<double>&, const std::string&);
template void LDMax::write<double>(const LDScore::Input&, int, double, bool,
                                   const std::vector<std::string>&, const std::vector<double>&, const std::string&);
