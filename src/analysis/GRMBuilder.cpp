#include "infra/cpu.h"

#include "analysis/GRMBuilder.h"

#include "data/io/DenseGRM.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <ostream>
#include <vector>

namespace {

void summarize(const Eigen::MatrixXd& matrix, int numIndi, double& diagMean, double& diagVariance,
               double& offMean, double& offVariance) {
    diagMean = matrix.diagonal().mean();
    diagVariance = (matrix.diagonal() - Eigen::VectorXd::Constant(numIndi, diagMean)).squaredNorm() / (numIndi - 1.0);
    const double offCount = 0.5 * numIndi * (numIndi - 1.0);
    offMean = 0.0;
    for (int i = 1; i < numIndi; i++) offMean += matrix.row(i).segment(0, i).sum();
    offMean /= offCount;
    offVariance = 0.0;
    for (int i = 1; i < numIndi; i++) {
        offVariance += (matrix.row(i).segment(0, i) - Eigen::VectorXd::Constant(i, offMean).transpose()).squaredNorm();
    }
    offVariance /= offCount - 1.0;
}

} // namespace

void GRMBuilder::build(Input& input) {
    const int numIndi = input.keep.size();
    const int numMarker = input.include.size();
    if (!input.mlma) {
        LOGGER << "\nCalculating the" << (input.dominance ? " dominance" : "")
               << " genetic relationship matrix (GRM)" << (input.xChromosome ? " for the X chromosome" : "")
               << (input.dosage ? " using imputed dosage data" : "")
               << " ... (Note: default speed-optimized mode, may use huge RAM)" << std::endl;
    } else {
        LOGGER << "\nCalculating the genetic relationship matrix (GRM) ... " << std::endl;
    }

    std::vector<std::vector<int>> missingPositions;
    std::vector<std::vector<bool>> valid;
    if (input.haveMissing) {
        missingPositions.resize(numIndi);
        valid.resize(numIndi);
        #pragma omp parallel for
        for (int i = 0; i < numIndi; i++) {
            valid[i].resize(numMarker);
            for (int j = 0; j < numMarker; j++) {
                if (input.genotypes(i, j) < 1e5) {
                    valid[i][j] = true;
                } else {
                    input.genotypes(i, j) = 0.0;
                    missingPositions[i].push_back(j);
                    valid[i][j] = false;
                }
            }
        }
        input.counts.resize(numIndi, numIndi);
        #pragma omp parallel for
        for (int i = 0; i < numIndi; i++) {
            for (int j = 0; j <= i; j++) {
                int missing = 0;
                for (int k = 0; k < static_cast<int>(missingPositions[j].size()); k++) {
                    missing += static_cast<int>(valid[i][missingPositions[j][k]]);
                }
                input.counts(i, j) = numMarker - missingPositions[i].size() - missing;
                input.counts(j, i) = input.counts(i, j);
            }
        }
    } else {
        input.counts = Eigen::MatrixXf::Constant(numIndi, numIndi, numMarker);
    }

    #ifdef SINGLE_PRECISION
    input.matrix = input.genotypes * input.genotypes.transpose();
    #else
    input.matrix = (input.genotypes * input.genotypes.transpose()).cast<double>();
    #endif
    if (input.method == 1) input.counts = input.counts.array() * input.markerSd.mean();

    #pragma omp parallel for
    for (int i = 0; i < numIndi; i++) {
        for (int j = 0; j <= i; j++) {
            if (input.counts(i, j) > 0) input.matrix(i, j) /= input.counts(i, j);
            else input.matrix(i, j) = 0.0;
            input.matrix(j, i) = input.matrix(i, j);
        }
    }

    double diagMean = 0.0;
    double diagVariance = 0.0;
    double offMean = 0.0;
    double offVariance = 0.0;
    summarize(input.matrix, numIndi, diagMean, diagVariance, offMean, offVariance);
    LOGGER << "\nSummary of the GRM:" << std::endl;
    LOGGER << "Mean of diagonals = " << diagMean << std::endl;
    LOGGER << "Variance of diagonals = " << diagVariance << std::endl;
    LOGGER << "Mean of off-diagonals = " << offMean << std::endl;
    LOGGER << "Variance of off-diagonals = " << offVariance << std::endl;

    if (input.f3) {
        #pragma omp parallel for
        for (int i = 0; i < numIndi; i++) {
            input.matrix(i, i) = 0.0;
            double nonMissing = 0.0;
            for (int j = 0; j < numMarker; j++) {
                if (input.genotypes(i, j) < 1e5) {
                    input.matrix(i, i) += input.genotypes(i, j) *
                                          (input.genotypes(i, j) + (input.mu[input.include[j]] - 1.0) * input.markerSd[j]);
                    nonMissing += 1.0;
                }
            }
            input.matrix(i, i) /= nonMissing;
        }
    }

    if (input.inbred) {
        #pragma omp parallel for
        for (int i = 0; i < numIndi; i++) {
            for (int j = 0; j <= i; j++) input.matrix(i, j) *= 0.5;
        }
    }

    if (input.mlma && input.method == 0) {
        for (int j = 0; j < numMarker; j++) {
            if (std::fabs(input.markerSd[j]) < 1.0e-50) input.markerSd[j] = 0.0;
            else input.markerSd[j] = 1.0 / input.markerSd[j];
        }
        #pragma omp parallel for
        for (int i = 0; i < numIndi; i++) {
            for (int j = 0; j < numMarker; j++) {
                if (input.genotypes(i, j) < 1e5) input.genotypes(i, j) *= input.markerSd[j];
                else input.genotypes(i, j) = 0.0;
            }
        }
    } else if (!input.mlma) {
        DenseGRM::Output output{input.matrix, input.counts,
                                input.familyIds, input.individualIds, input.keep};
        DenseGRM::write(output, input.outputPrefix, input.outputBinary);
    }
}
