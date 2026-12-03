#include "infra/numeric_backend.h"

#include "analysis/cojo/SBLUP.h"

#include "infra/Logger.h"

#include <Eigen/Dense>
#include <Eigen/SparseCholesky>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <ostream>
#include <string>
#include <vector>

template <typename Scalar>
SBLUP::Vector<Scalar> SBLUP::estimate(const Input<Scalar>& input) {
    using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;

    const int numIndi = input.sampleCount;
    const int numMarker = input.include.size();
    Vector<Scalar> genotypeScore(numMarker);
    uint64_t errorCount = 0;
    for (int i = 0; i < numMarker; i++) {
        genotypeScore[i] = std::sqrt(input.genotypeVariance[i]) * input.reportedSampleSize[i] * input.beta[i];
        if (input.referenceGenotypeVariance[i] < 1e-10) errorCount++;
    }
    if (errorCount > 0) LOGGER.e(0, "there are " + std::to_string(errorCount) + " SNPs with MAF=0.");

    LOGGER << "Calculating the LD correlation matrix of all the " << numMarker << " SNPs..." << std::endl;
    Sparse ldMatrix(numMarker, numMarker);
    std::vector<int> elementCounts(numMarker);
    for (int i = 0; i < numMarker; i++) {
        int count = 1;
        for (int j = i + 1; j < numMarker; j++) {
            if (input.chromosomes[input.include[i]] == input.chromosomes[input.include[j]] &&
                std::abs(input.positions[input.include[i]] - input.positions[input.include[j]]) < input.windowSize) {
                count++;
            }
        }
        elementCounts[i] = count;
    }
    ldMatrix.reserve(elementCounts);

    for (int i = 0; i < numMarker; i++) {
        const Vector<Scalar> x_i = input.readStandardized(i);
        ldMatrix.insertBackUncompressed(i, i) = input.reportedSampleSize[i] + input.lambda;
        #pragma omp parallel for ordered schedule(static)
        for (int j = i + 1; j < numMarker; j++) {
            if (input.chromosomes[input.include[i]] == input.chromosomes[input.include[j]] &&
                std::abs(input.positions[input.include[i]] - input.positions[input.include[j]]) < input.windowSize) {
                const Vector<Scalar> x_j = input.readStandardized(j);
                const double product = x_i.dot(x_j) / static_cast<double>(numIndi);
                const double value = product * std::min(input.Nd[i], input.Nd[j]) *
                                     std::sqrt(input.genotypeVariance[i] * input.genotypeVariance[j] / (input.referenceGenotypeVariance[i] * input.referenceGenotypeVariance[j]));
                #pragma omp ordered
                {
                    ldMatrix.insertBackUncompressed(j, i) = value;
                }
            }
        }
        if ((i + 1) % 1000 == 0 || (i + 1) == numMarker) LOGGER << i + 1 << " of " << numMarker << " SNPs.\r";
    }

    LOGGER << "Estimating the joint effects of all SNPs ..." << std::endl;
    Eigen::SimplicialLDLT<Sparse> solver;
    solver.compute(ldMatrix);
    if (solver.info() != Eigen::Success) {
        LOGGER.e(0, "decomposition failed. The SNP correlation matrix is not positive definite.");
    }
    const Vector<Scalar> joint = solver.solve(genotypeScore);
    if (solver.info() != Eigen::Success) {
        LOGGER.e(0, "solving failed. Unable to solve the BLUP equation.");
    }
    return joint;
}

template SBLUP::Vector<float> SBLUP::estimate<float>(const Input<float>&);
template SBLUP::Vector<double> SBLUP::estimate<double>(const Input<double>&);
