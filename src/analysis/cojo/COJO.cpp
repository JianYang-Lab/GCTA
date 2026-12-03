#include "infra/numeric_backend.h"

#include "analysis/cojo/COJO.h"

#include "analysis/stat/Distributions.h"
#include "analysis/stat/StatLib.h"

#include "infra/Logger.h"

#include <Eigen/Dense>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <ostream>
#include <string>
#include <vector>

void COJO::partitionGiven(const std::vector<std::string>& requestedSnps,
                          const std::vector<std::string>& snpNames, const std::vector<int>& include,
                          std::vector<int>& given, std::vector<int>& remaining) {
    std::map<std::string, int> requested;
    given.clear();
    remaining.clear();
    for (size_t i = 0; i < requestedSnps.size(); i++) requested.insert({requestedSnps[i], i});
    for (size_t i = 0; i < include.size(); i++) {
        if (requested.find(snpNames[include[i]]) != requested.end()) given.push_back(i);
        else remaining.push_back(i);
    }
}

void COJO::writeGiven(std::ostream& out, const std::vector<GivenRecord>& records) {
    out << "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp" << std::endl;
    for (const GivenRecord& record : records) {
        out << record.chr << "\t" << record.snp << "\t" << record.bp << "\t" << record.refA << "\t"
            << record.freq << "\t" << record.beta << "\t" << record.se << "\t" << record.pval << std::endl;
    }
}

void COJO::writeConditional(std::ostream& out, const std::vector<ConditionalRecord>& records,
                            bool gcAdjusted, double pThreshold) {
    out << "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp" << (gcAdjusted ? "_GC" : "")
        << "\tn\tfreq_geno\tbC\tbC_se\tpC" << (gcAdjusted ? "_GC" : "") << std::endl;
    const bool writeAll = pThreshold < 0;
    for (const ConditionalRecord& record : records) {
        if (!writeAll && !(record.conditionalP < pThreshold)) continue;
        out << record.chr << "\t" << record.snp << "\t" << record.bp << "\t" << record.refA << "\t"
            << record.freq << "\t" << record.beta << "\t" << record.se << "\t" << record.pval << "\t"
            << record.sampleSize << "\t" << record.freqGeno << "\t";
        if (writeAll && record.conditionalP > 1.5) out << "NA\tNA\tNA" << std::endl;
        else out << record.conditionalBeta << "\t" << record.conditionalSe << "\t" << record.conditionalP << std::endl;
    }
}

void COJO::writeJoint(std::ostream& out, const std::vector<JointRecord>& records, bool gcAdjusted) {
    out << "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp" << (gcAdjusted ? "_GC" : "")
        << "\tn\tfreq_geno\tbJ\tbJ_se\tpJ" << (gcAdjusted ? "_GC" : "") << "\tLD_r" << std::endl;
    for (size_t i = 0; i < records.size(); i++) {
        const JointRecord& record = records[i];
        out << record.chr << "\t" << record.snp << "\t" << record.bp << "\t" << record.refA << "\t"
            << record.freq << "\t" << record.beta << "\t" << record.se << "\t" << record.pval << "\t"
            << record.sampleSize << "\t" << record.freqGeno << "\t" << record.jointBeta << "\t" << record.jointSe << "\t"
            << record.jointP << "\t";
        if (i == records.size() - 1) out << 0 << std::endl;
        else out << record.nextLd << std::endl;
    }
}

template <typename Scalar>
void COJO::summaryMoments(const Vector<Scalar>& frequency, const Vector<Scalar>& beta,
                          const Vector<Scalar>& betaSe, const Vector<Scalar>& originalN,
                          const Vector<Scalar>& genotypeVariance, double phenotypicVariance,
                          bool actualGenotypes, Vector<Scalar>& computedGenotypeVariance, Vector<Scalar>& Nd) {
    if (actualGenotypes) {
        computedGenotypeVariance = genotypeVariance;
        Nd = originalN;
    } else {
        computedGenotypeVariance = 2.0 * frequency.array() * (1.0 - frequency.array());
        Nd.resize(frequency.size());
        const int numFrequency = static_cast<int>(frequency.size());
        for (int i = 0; i < numFrequency; i++) {
            Nd[i] = (phenotypicVariance - computedGenotypeVariance[i] * beta[i] * beta[i]) /
                        (computedGenotypeVariance[i] * betaSe[i] * betaSe[i]) +
                    1;
        }
    }
}

template <typename Scalar>
void COJO::writeLd(std::ostream& out, const std::vector<std::string>& names,
                   const Matrix<Scalar>& correlation) {
    out << "SNP\t";
    for (const std::string& name : names) out << name << "\t";
    out << std::endl;
    for (size_t i = 0; i < names.size(); i++) {
        out << names[i] << "\t";
        for (size_t j = 0; j < names.size(); j++) out << correlation(i, j) << "\t";
        out << std::endl;
    }
}

template <typename Scalar>
bool COJO::initializeB(const SparseInput<Scalar>& input, const std::vector<int>& indices,
                       Sparse<Scalar>& ldMatrix, Sparse<Scalar>& sampleSizeWeightedLd, Sparse<Scalar>& inverseLd,
                       Sparse<Scalar>& inverseSampleSizeWeightedLd, Vector<Scalar>& genotypeVarianceSampleSize) {
    const int numSamples = input.sampleCount;
    double ld_value = 0.0;
    Vector<Scalar> diagB(indices.size());
    ldMatrix.resize(indices.size(), indices.size());
    sampleSizeWeightedLd.resize(indices.size(), indices.size());
    genotypeVarianceSampleSize.resize(indices.size());
    const int numIndices = static_cast<int>(indices.size());
    for (int i = 0; i < numIndices; i++) {
        genotypeVarianceSampleSize[i] = input.genotypeVariance[indices[i]] * input.Nd[indices[i]];
        ldMatrix.startVec(i);
        sampleSizeWeightedLd.startVec(i);
        ldMatrix.insertBack(i, i) = input.referenceGenotypeVariance[indices[i]];
        sampleSizeWeightedLd.insertBack(i, i) = genotypeVarianceSampleSize[i];
        diagB[i] = input.referenceGenotypeVariance[indices[i]];
        const Vector<Scalar> x_i = input.readGenotype(indices[i]);
        for (int j = i + 1; j < numIndices; j++) {
            if (input.actualGenotypes ||
                (input.chromosomes[input.include[indices[i]]] == input.chromosomes[input.include[indices[j]]] &&
                 std::abs(input.positions[input.include[indices[i]]] - input.positions[input.include[indices[j]]]) < input.windowSize)) {
                const Vector<Scalar> x_j = input.readGenotype(indices[j]);
                ld_value = x_i.dot(x_j) / static_cast<double>(numSamples);
                ldMatrix.insertBack(j, i) = ld_value;
                sampleSizeWeightedLd.insertBack(j, i) = ld_value * std::min(input.Nd[indices[i]], input.Nd[indices[j]]) *
                                                        std::sqrt(input.genotypeVariance[indices[i]] * input.genotypeVariance[indices[j]] /
                                                                  (input.referenceGenotypeVariance[indices[i]] * input.referenceGenotypeVariance[indices[j]]));
            }
        }
    }
    ldMatrix.finalize();
    sampleSizeWeightedLd.finalize();

    Eigen::SimplicialLDLT<Sparse<Scalar>> ldDecomposition(ldMatrix);
    if (ldDecomposition.vectorD().minCoeff() < 0 ||
        std::sqrt(ldDecomposition.vectorD().maxCoeff() / ldDecomposition.vectorD().minCoeff()) > 30) return false;
    inverseLd.resize(indices.size(), indices.size());
    inverseLd.setIdentity();
    inverseLd = ldDecomposition.solve(inverseLd).eval();
    if ((1 - Vector<Scalar>::Constant(indices.size(), 1).array() /
                 (diagB.array() * inverseLd.diagonal().array()))
            .maxCoeff() > input.collinear) return false;
    Eigen::SimplicialLDLT<Sparse<Scalar>> sampleSizeWeightedLdDecomposition(sampleSizeWeightedLd);
    inverseSampleSizeWeightedLd.resize(indices.size(), indices.size());
    inverseSampleSizeWeightedLd.setIdentity();
    inverseSampleSizeWeightedLd = sampleSizeWeightedLdDecomposition.solve(inverseSampleSizeWeightedLd).eval();
    return true;
}

template <typename Scalar>
void COJO::initializeZ(const SparseInput<Scalar>& input, const std::vector<int>& indices,
                       Sparse<Scalar>& referenceLd, Sparse<Scalar>& sampleSizeWeightedReferenceLd) {
    const int numSamples = input.sampleCount;
    double ld_value = 0.0;
    referenceLd.resize(indices.size(), input.include.size());
    sampleSizeWeightedReferenceLd.resize(indices.size(), input.include.size());
    const int numIncludeSnps = static_cast<int>(input.include.size());
    const int numIndices = static_cast<int>(indices.size());
    for (int j = 0; j < numIncludeSnps; j++) {
        referenceLd.startVec(j);
        sampleSizeWeightedReferenceLd.startVec(j);
        const Vector<Scalar> x_j = input.readGenotype(j);
        for (int i = 0; i < numIndices; i++) {
            if (input.actualGenotypes ||
                (indices[i] != j &&
                 input.chromosomes[input.include[indices[i]]] == input.chromosomes[input.include[j]] &&
                 std::abs(input.positions[input.include[indices[i]]] - input.positions[input.include[j]]) < input.windowSize)) {
                const Vector<Scalar> x_i = input.readGenotype(indices[i]);
                ld_value = x_j.dot(x_i) / static_cast<double>(numSamples);
                referenceLd.insertBack(i, j) = ld_value;
                sampleSizeWeightedReferenceLd.insertBack(i, j) = ld_value * std::min(input.Nd[indices[i]], input.Nd[j]) *
                                                                 std::sqrt(input.genotypeVariance[indices[i]] * input.genotypeVariance[j] /
                                                                           (input.referenceGenotypeVariance[indices[i]] * input.referenceGenotypeVariance[j]));
            }
        }
    }
    referenceLd.finalize();
    sampleSizeWeightedReferenceLd.finalize();
}

template <typename Scalar>
bool COJO::insertBAndZ(const SparseInput<Scalar>& input, const std::vector<int>& indices,
                       int insertIndex, SparseInsertionState<Scalar>& state) {
    const int numSamples = input.sampleCount;
    double ld_value = 0.0;
    std::vector<int> ix(indices);
    ix.push_back(insertIndex);
    std::stable_sort(ix.begin(), ix.end());
    Sparse<Scalar> ldMatrixBuffer(state.ldMatrix), sampleSizeWeightedLdBuffer(state.sampleSizeWeightedLd);
    state.ldMatrix.resize(ix.size(), ix.size());
    state.sampleSizeWeightedLd.resize(ix.size(), ix.size());
    bool get_insert_col = false, get_insert_row = false;
    Vector<Scalar> diagB(ix.size());
    Vector<Scalar> x_i(input.sampleCount), x_j(input.sampleCount);
    const int numIx = static_cast<int>(ix.size());
    for (int j = 0; j < numIx; j++) {
        state.ldMatrix.startVec(j);
        state.sampleSizeWeightedLd.startVec(j);
        state.ldMatrix.insertBack(j, j) = input.referenceGenotypeVariance[ix[j]];
        state.sampleSizeWeightedLd.insertBack(j, j) = input.genotypeVariance[ix[j]] * input.Nd[ix[j]];
        diagB[j] = input.referenceGenotypeVariance[ix[j]];
        if (insertIndex == ix[j]) get_insert_col = true;
        get_insert_row = get_insert_col;
        x_j = input.readGenotype(ix[j]);
        for (int i = j + 1; i < numIx; i++) {
            if (insertIndex == ix[i]) get_insert_row = true;
            if (insertIndex == ix[j] || insertIndex == ix[i]) {
                if (input.actualGenotypes ||
                    (input.chromosomes[input.include[ix[i]]] == input.chromosomes[input.include[ix[j]]] &&
                     std::abs(input.positions[input.include[ix[i]]] - input.positions[input.include[ix[j]]]) < input.windowSize)) {
                    x_i = input.readGenotype(ix[i]);
                    ld_value = x_i.dot(x_j) / static_cast<double>(numSamples);
                    state.ldMatrix.insertBack(i, j) = ld_value;
                    state.sampleSizeWeightedLd.insertBack(i, j) = ld_value * std::min(input.Nd[ix[i]], input.Nd[ix[j]]) *
                                                                  std::sqrt(input.genotypeVariance[ix[i]] * input.genotypeVariance[ix[j]] /
                                                                            (input.referenceGenotypeVariance[ix[i]] * input.referenceGenotypeVariance[ix[j]]));
                }
            } else {
                if (ldMatrixBuffer.coeff(i - get_insert_row, j - get_insert_col) != 0) {
                    state.ldMatrix.insertBack(i, j) = ldMatrixBuffer.coeff(i - get_insert_row, j - get_insert_col);
                    state.sampleSizeWeightedLd.insertBack(i, j) = sampleSizeWeightedLdBuffer.coeff(i - get_insert_row, j - get_insert_col);
                }
            }
        }
    }
    state.ldMatrix.finalize();
    state.sampleSizeWeightedLd.finalize();
    Eigen::SimplicialLDLT<Sparse<Scalar>> ldDecomposition(state.ldMatrix);
    state.inverseLd.resize(ix.size(), ix.size());
    state.inverseLd.setIdentity();
    state.inverseLd = ldDecomposition.solve(state.inverseLd).eval();
    if (ldDecomposition.vectorD().minCoeff() < 0 ||
        std::sqrt(ldDecomposition.vectorD().maxCoeff() / ldDecomposition.vectorD().minCoeff()) > 30 ||
        (1 - Vector<Scalar>::Constant(ix.size(), 1).array() /
                 (diagB.array() * state.inverseLd.diagonal().array()))
                .maxCoeff() > input.collinear) {
        state.collinearRemovals++;
        state.ldMatrix = ldMatrixBuffer;
        state.sampleSizeWeightedLd = sampleSizeWeightedLdBuffer;
        return false;
    }
    Eigen::SimplicialLDLT<Sparse<Scalar>> sampleSizeWeightedLdDecomposition(state.sampleSizeWeightedLd);
    state.inverseSampleSizeWeightedLd.resize(ix.size(), ix.size());
    state.inverseSampleSizeWeightedLd.setIdentity();
    state.inverseSampleSizeWeightedLd = sampleSizeWeightedLdDecomposition.solve(state.inverseSampleSizeWeightedLd).eval();
    state.genotypeVarianceSampleSize.resize(ix.size());
    for (int j = 0; j < numIx; j++) {
        state.genotypeVarianceSampleSize[j] = input.genotypeVariance[ix[j]] * input.Nd[ix[j]];
    }

    if (state.sampleSizeWeightedReferenceLd.cols() < 1) return true;
    Sparse<Scalar> referenceLdBuffer(state.referenceLd), sampleSizeWeightedReferenceLdBuffer(state.sampleSizeWeightedReferenceLd);
    state.referenceLd.resize(ix.size(), input.include.size());
    state.sampleSizeWeightedReferenceLd.resize(ix.size(), input.include.size());
    const int numIncludeSnps = static_cast<int>(input.include.size());
    for (int j = 0; j < numIncludeSnps; j++) {
        state.referenceLd.startVec(j);
        state.sampleSizeWeightedReferenceLd.startVec(j);
        get_insert_row = false;
        x_j = input.readGenotype(j);
        for (int i = 0; i < numIx; i++) {
            if (insertIndex == ix[i]) {
                if (input.actualGenotypes ||
                    (ix[i] != j &&
                     input.chromosomes[input.include[ix[i]]] == input.chromosomes[input.include[j]] &&
                     std::abs(input.positions[input.include[ix[i]]] - input.positions[input.include[j]]) < input.windowSize)) {
                    x_i = input.readGenotype(ix[i]);
                    ld_value = x_j.dot(x_i) / static_cast<double>(numSamples);
                    state.referenceLd.insertBack(i, j) = ld_value;
                    state.sampleSizeWeightedReferenceLd.insertBack(i, j) = ld_value * std::min(input.Nd[ix[i]], input.Nd[j]) *
                                                                           std::sqrt(input.genotypeVariance[ix[i]] * input.genotypeVariance[j] /
                                                                                     (input.referenceGenotypeVariance[ix[i]] * input.referenceGenotypeVariance[j]));
                }
                get_insert_row = true;
            } else {
                if (referenceLdBuffer.coeff(i - get_insert_row, j) != 0) {
                    state.referenceLd.insertBack(i, j) = referenceLdBuffer.coeff(i - get_insert_row, j);
                    state.sampleSizeWeightedReferenceLd.insertBack(i, j) = sampleSizeWeightedReferenceLdBuffer.coeff(i - get_insert_row, j);
                }
            }
        }
    }
    state.referenceLd.finalize();
    state.sampleSizeWeightedReferenceLd.finalize();
    return true;
}

template <typename Scalar>
void COJO::eraseBAndZ(const SparseInput<Scalar>& input, const std::vector<int>& selectedIndices,
                      int eraseIndex, SparseErasureState<Scalar>& state) {
    Sparse<Scalar> ldMatrixBuffer(state.ldMatrix), sampleSizeWeightedLdBuffer(state.sampleSizeWeightedLd);
    state.ldMatrix.resize(selectedIndices.size() - 1, selectedIndices.size() - 1);
    state.sampleSizeWeightedLd.resize(selectedIndices.size() - 1, selectedIndices.size() - 1);
    state.genotypeVarianceSampleSize.resize(selectedIndices.size() - 1);
    bool get_insert_col = false, get_insert_row = false;
    const int numSelected = static_cast<int>(selectedIndices.size());
    const int numIncludeSnps = static_cast<int>(input.include.size());
    for (int j = 0; j < numSelected; j++) {
        if (eraseIndex == selectedIndices[j]) {
            get_insert_col = true;
            continue;
        }
        state.ldMatrix.startVec(j - get_insert_col);
        state.sampleSizeWeightedLd.startVec(j - get_insert_col);
        state.genotypeVarianceSampleSize[j - get_insert_col] = input.genotypeVariance[selectedIndices[j]] * input.Nd[selectedIndices[j]];
        get_insert_row = get_insert_col;
        for (int i = j; i < numSelected; i++) {
            if (eraseIndex == selectedIndices[i]) {
                get_insert_row = true;
                continue;
            }
            if (ldMatrixBuffer.coeff(i, j) != 0) {
                state.ldMatrix.insertBack(i - get_insert_row, j - get_insert_col) = ldMatrixBuffer.coeff(i, j);
                state.sampleSizeWeightedLd.insertBack(i - get_insert_row, j - get_insert_col) = sampleSizeWeightedLdBuffer.coeff(i, j);
            }
        }
    }
    state.ldMatrix.finalize();
    state.sampleSizeWeightedLd.finalize();

    if (state.sampleSizeWeightedReferenceLd.cols() < 1) return;

    state.inverseLd.resize(selectedIndices.size() - 1, selectedIndices.size() - 1);
    state.inverseLd.setIdentity();
    state.inverseSampleSizeWeightedLd.resize(selectedIndices.size() - 1, selectedIndices.size() - 1);
    state.inverseSampleSizeWeightedLd.setIdentity();
    if (selectedIndices.size() > 1) {
        Eigen::SimplicialLDLT<Sparse<Scalar>> ldDecomposition(state.ldMatrix);
        state.inverseLd = ldDecomposition.solve(state.inverseLd).eval();
        Eigen::SimplicialLDLT<Sparse<Scalar>> sampleSizeWeightedLdDecomposition(state.sampleSizeWeightedLd);
        state.inverseSampleSizeWeightedLd = sampleSizeWeightedLdDecomposition.solve(state.inverseSampleSizeWeightedLd).eval();
    }

    if (selectedIndices.size() > 1) {
        Sparse<Scalar> referenceLdBuffer(state.referenceLd), sampleSizeWeightedReferenceLdBuffer(state.sampleSizeWeightedReferenceLd);
        state.referenceLd.resize(selectedIndices.size() - 1, input.include.size());
        state.sampleSizeWeightedReferenceLd.resize(selectedIndices.size() - 1, input.include.size());
        for (int j = 0; j < numIncludeSnps; j++) {
            state.referenceLd.startVec(j);
            state.sampleSizeWeightedReferenceLd.startVec(j);
            get_insert_row = false;
            for (int i = 0; i < numSelected; i++) {
                if (eraseIndex == selectedIndices[i]) {
                    get_insert_row = true;
                    continue;
                }
                if (referenceLdBuffer.coeff(i, j) != 0) {
                    state.referenceLd.insertBack(i - get_insert_row, j) = referenceLdBuffer.coeff(i, j);
                    state.sampleSizeWeightedReferenceLd.insertBack(i - get_insert_row, j) = sampleSizeWeightedReferenceLdBuffer.coeff(i, j);
                }
            }
        }
    } else {
        state.referenceLd.resize(0, 0);
        state.sampleSizeWeightedReferenceLd.resize(0, 0);
    }
    state.referenceLd.finalize();
    state.sampleSizeWeightedReferenceLd.finalize();
}

template <typename Scalar>
COJO::Matrix<Scalar> COJO::ldCorrelation(const Sparse<Scalar>& ldMatrix, const Vector<Scalar>& referenceGenotypeVariance,
                                         const std::vector<int>& indices) {
    Vector<Scalar> sd(indices.size());
    const int numIndices = static_cast<int>(indices.size());
    for (int i = 0; i < numIndices; i++) sd[i] = std::sqrt(referenceGenotypeVariance[indices[i]]);
    Matrix<Scalar> correlation(indices.size(), indices.size());
    for (int j = 0; j < numIndices; j++) {
        correlation(j, j) = 1.0;
        for (int i = j + 1; i < numIndices; i++) {
            correlation(i, j) = correlation(j, i) = ldMatrix.coeff(i, j) / sd[i] / sd[j];
        }
    }
    return correlation;
}

template <typename Scalar>
double COJO::residualVariance(const Input<Scalar>& input, const std::vector<int>& selected,
                              const Vector<Scalar>& jointEffects, const Vector<Scalar>& marginalEffects) {
    double variance = 0.0;
    const int numSnp = jointEffects.size();
    std::vector<double> sampleSizes(numSnp);
    for (int k = 0; k < numSnp; k++) {
        sampleSizes[k] = input.Nd[selected[k]];
        variance += input.genotypeVarianceSampleSize[k] * jointEffects[k] * marginalEffects[k];
    }
    const double medianSampleSize = StatLib::median(sampleSizes);
    if (medianSampleSize - numSnp < 1) {
        LOGGER.e(0, "no degree of freedom is left for the residues. The model is over-fitted. Please specify a more stringent p-value cut-off.");
    }
    variance = ((medianSampleSize - 1) * input.phenotypicVariance - variance) / (medianSampleSize - numSnp);
    if (variance <= 0.0) {
        LOGGER.e(0, "residual variance is out of boundary. The model is over-fitted. Please specify a more stringent p-value cut-off.");
    }
    return variance;
}

template <typename Scalar>
void COJO::joint(const Input<Scalar>& input, const std::vector<int>& indices,
                 Vector<Scalar>& effects, Vector<Scalar>& standardErrors, Vector<Scalar>& pvalues) {
    if (input.sampleSizeWeightedLd.cols() < 1) {
        if (!input.initializeB(indices)) {
            LOGGER.e(0, "there is a collinearity problem of the given list of SNPs.\nYou can try the option --cojo-slct to remove one of each pair of highly correlated SNPs.");
        }
    }

    const int numSnp = indices.size();
    double chisq = 0.0;
    Vector<Scalar> marginal(numSnp);
    for (int i = 0; i < numSnp; i++) marginal[i] = input.beta[indices[i]];
    effects.resize(numSnp);
    standardErrors.resize(numSnp);
    pvalues.resize(numSnp);
    effects = input.inverseSampleSizeWeightedLd * input.genotypeVarianceSampleSize.asDiagonal() * marginal;
    standardErrors = input.inverseSampleSizeWeightedLd.diagonal();
    pvalues = Vector<Scalar>::Ones(numSnp);
    if (input.actualGenotypes) input.residualVariance = residualVariance(input, indices, effects, marginal);
    standardErrors *= input.residualVariance;
    for (int i = 0; i < numSnp; i++) {
        if (standardErrors[i] > 1.0e-30) {
            standardErrors[i] = std::sqrt(standardErrors[i]);
            chisq = effects[i] / standardErrors[i];
            if (input.gc > 0) pvalues[i] = Distributions::chiSquareUpperSentinel(chisq * chisq / input.gc, 1);
            else pvalues[i] = Distributions::chiSquareUpperSentinel(chisq * chisq, 1);
        } else {
            effects[i] = 0.0;
            standardErrors[i] = 0.0;
        }
    }
}

template <typename Scalar>
void COJO::conditional(const Input<Scalar>& input, const std::vector<int>& selected,
                       const std::vector<int>& remaining, Vector<Scalar>& effects,
                       Vector<Scalar>& standardErrors, Vector<Scalar>& pvalues) {
    if (selected.size() < 1) LOGGER.e(0, "Warning, this should not happend");
    if (input.sampleSizeWeightedLd.cols() < 1) {
        if (!input.initializeB(selected)) {
            LOGGER.e(0, "there is a collinearity problem of the given list of SNPs.\nYou can try the option --cojo-slct to remove one of each pair of highly correlated SNPs.");
        }
    }
    if (input.sampleSizeWeightedReferenceLd.cols() < 1) input.initializeZ(selected);

    const int numSnp = selected.size();
    double chisq = 0.0;
    Vector<Scalar> marginal(numSnp), marginalSe(numSnp);
    for (int i = 0; i < numSnp; i++) {
        marginal[i] = input.beta[selected[i]];
        marginalSe[i] = input.betaSe[selected[i]];
    }
    const Vector<Scalar> jointEffects = input.inverseSampleSizeWeightedLd * input.genotypeVarianceSampleSize.asDiagonal() * marginal;
    if (input.actualGenotypes) input.residualVariance = residualVariance(input, selected, jointEffects, marginal);

    double diagonalWeight = 0.0;
    effects = Vector<Scalar>::Zero(remaining.size());
    standardErrors = Vector<Scalar>::Zero(remaining.size());
    pvalues = Vector<Scalar>::Constant(remaining.size(), 2.0);
    Vector<Scalar> weightedReferenceLdInverseProduct(numSnp), referenceLdInverseProduct(numSnp);
    const double cutoff = 1e-10 * input.phenotypicVariance;
    const int numRemaining = static_cast<int>(remaining.size());
    for (int i = 0; i < numRemaining; i++) {
        const int j = remaining[i];
        diagonalWeight = input.genotypeVariance[j] * input.Nd[j];
        if (!StatLib::nearlyEqual(diagonalWeight, 0.0)) {
            weightedReferenceLdInverseProduct = input.sampleSizeWeightedReferenceLd.col(j).transpose() * input.inverseSampleSizeWeightedLd;
            referenceLdInverseProduct = input.referenceLd.col(j).transpose() * input.inverseLd;
            if (input.referenceLd.col(j).dot(referenceLdInverseProduct) / input.referenceGenotypeVariance[j] < input.collinear) {
                effects[i] = input.beta[j] - weightedReferenceLdInverseProduct.cwiseProduct(input.genotypeVarianceSampleSize).dot(marginal) / diagonalWeight;
                standardErrors[i] = 1 / diagonalWeight;
            }
        }
        if (input.actualGenotypes) {
            standardErrors[i] *= input.residualVariance - (diagonalWeight * effects[i] * input.beta[j]) / (input.Nd[j] - numSnp - 1);
        } else {
            standardErrors[i] *= input.residualVariance;
        }
        if (standardErrors[i] > cutoff) {
            standardErrors[i] = std::sqrt(standardErrors[i]);
            chisq = effects[i] / standardErrors[i];
            if (input.gc > 0) pvalues[i] = Distributions::chiSquareUpperSentinel(chisq * chisq / input.gc, 1);
            else pvalues[i] = Distributions::chiSquareUpperSentinel(chisq * chisq, 1);
        }
    }
}

template <typename Scalar>
bool COJO::selectEntry(const EntryState<Scalar>& state, double pCutoff) {
    state.conditionalCallback(state.selected, state.remaining, state.effects,
                              state.standardErrors, state.pvalues);
    std::vector<double> pvalueBuffer;
    pvalueBuffer.resize(state.pvalues.size());
    const int numPvalues = static_cast<int>(state.pvalues.size());
    for (int i = 0; i < numPvalues; i++) pvalueBuffer[i] = state.pvalues[i];
    while (true) {
        const int minIndex = static_cast<int>(
            std::min_element(pvalueBuffer.begin(), pvalueBuffer.end()) - pvalueBuffer.begin());
        if (pvalueBuffer[minIndex] >= pCutoff) return false;
        if (state.insertCallback(state.selected, state.remaining[minIndex])) {
            state.selected.push_back(state.remaining[minIndex]);
            std::stable_sort(state.selected.begin(), state.selected.end());
            state.remaining.erase(state.remaining.begin() + minIndex);
            return true;
        }
        pvalueBuffer.erase(pvalueBuffer.begin() + minIndex);
        state.remaining.erase(state.remaining.begin() + minIndex);
    }
}

template <typename Scalar>
void COJO::selectBackward(const BackwardState<Scalar>& state, double pCutoff) {
    std::vector<double> pvalueBuffer;
    while (!state.selected.empty()) {
        state.jointCallback(state.selected, state.effects, state.standardErrors, state.pvalues);
        pvalueBuffer.resize(state.pvalues.size());
        const int numPvalues = static_cast<int>(state.pvalues.size());
        for (int i = 0; i < numPvalues; i++) pvalueBuffer[i] = state.pvalues[i];
        const int worst = static_cast<int>(
            std::max_element(pvalueBuffer.begin(), pvalueBuffer.end()) - pvalueBuffer.begin());
        if (state.pvalues[worst] > pCutoff) {
            state.removals++;
            state.eraseCallback(state.selected, state.selected[worst]);
            state.selected.erase(state.selected.begin() + worst);
        } else break;
    }
}

template <typename Scalar>
void COJO::selectStepwise(const StepwiseState<Scalar>& state) {
    int i = 0;
    std::vector<double> chisq;

    for (i = 0; i < state.includeCount; i++) {
        state.remaining.push_back(i);
    }

    const int numRemaining = static_cast<int>(state.remaining.size());
    for (i = 0; i < numRemaining; i++) {
        chisq.push_back(state.marginalChisq[state.remaining[i]]);
    }

    int max_chisq_index = static_cast<int>(
        std::max_element(chisq.begin(), chisq.end()) - chisq.begin());
    if (state.marginalPvalues[state.remaining[max_chisq_index]] >= state.pCutoff) {
        return;
    } else {
        state.selected.push_back(state.remaining[max_chisq_index]);
    }

    state.remaining.erase(state.remaining.begin() + max_chisq_index);

    int prev_num = 0;
    int algorithm = state.algorithm;
    if (algorithm == 0 && state.pCutoff > 1e-3) {
        LOGGER << "Switched to perform a forward model selection because the significance level is too low..." << std::endl;
        algorithm = 1;
    }
    bool slct_only_contain_remain = true;
    while (!state.remaining.empty()) {
        if (state.selected.size() > 0) {
            slct_only_contain_remain = false;
            if (state.entryCallback(state.selected, state.remaining, state.effects,
                                    state.standardErrors, state.pvalues)) {
                if (algorithm == 0) {
                    state.backwardCallback(state.selected, state.effects,
                                           state.standardErrors, state.pvalues);
                }
            } else {
                break;
            }
        } else {
            chisq.clear();
            const int numRemainingNow = static_cast<int>(state.remaining.size());
            for (i = 0; i < numRemainingNow; i++) {
                chisq.push_back(state.marginalChisq[state.remaining[i]]);
            }
            int max_candidate_chisq_index = static_cast<int>(
                std::max_element(chisq.begin(), chisq.end()) - chisq.begin());
            if (state.marginalPvalues[state.remaining[max_candidate_chisq_index]] >= state.pCutoff) {
                break;
            } else {
                state.selected.push_back(state.remaining[max_candidate_chisq_index]);
            }
            state.remaining.erase(state.remaining.begin() + max_candidate_chisq_index);
            slct_only_contain_remain = true;
        }
        if (!slct_only_contain_remain) {
            if (state.selected.size() % 5 == 0 && state.selected.size() > static_cast<size_t>(prev_num))
                LOGGER << state.selected.size() << " associated SNPs have been selected." << std::endl;
            if (state.selected.size() > static_cast<size_t>(prev_num)) prev_num = state.selected.size();
            if (state.selected.size() >= state.topSNPs) break;
        }
    }
    if (slct_only_contain_remain) {
        if (algorithm == 0) {
            state.backwardCallback(state.selected, state.effects,
                                   state.standardErrors, state.pvalues);
        } else {
            LOGGER.e(0, "Warning, this should not happend");
        }
    }

    if (state.pCutoff > 1e-3) {
        LOGGER << "Performing backward elimination..." << std::endl;
        state.backwardCallback(state.selected, state.effects,
                               state.standardErrors, state.pvalues);
    }
    LOGGER << "Finally, " << state.selected.size() << " associated SNPs are selected." << std::endl;
}

template void COJO::summaryMoments<float>(const Vector<float>&, const Vector<float>&,
                                          const Vector<float>&, const Vector<float>&, const Vector<float>&, double, bool,
                                          Vector<float>&, Vector<float>&);
template void COJO::summaryMoments<double>(const Vector<double>&, const Vector<double>&,
                                           const Vector<double>&, const Vector<double>&, const Vector<double>&, double, bool,
                                           Vector<double>&, Vector<double>&);
template bool COJO::initializeB<float>(const SparseInput<float>&, const std::vector<int>&,
                                       Sparse<float>&, Sparse<float>&, Sparse<float>&, Sparse<float>&, Vector<float>&);
template bool COJO::initializeB<double>(const SparseInput<double>&, const std::vector<int>&,
                                        Sparse<double>&, Sparse<double>&, Sparse<double>&, Sparse<double>&, Vector<double>&);
template void COJO::initializeZ<float>(const SparseInput<float>&, const std::vector<int>&,
                                       Sparse<float>&, Sparse<float>&);
template void COJO::initializeZ<double>(const SparseInput<double>&, const std::vector<int>&,
                                        Sparse<double>&, Sparse<double>&);
template bool COJO::insertBAndZ<float>(const SparseInput<float>&, const std::vector<int>&,
                                       int, SparseInsertionState<float>&);
template bool COJO::insertBAndZ<double>(const SparseInput<double>&, const std::vector<int>&,
                                        int, SparseInsertionState<double>&);
template void COJO::eraseBAndZ<float>(const SparseInput<float>&, const std::vector<int>&,
                                      int, SparseErasureState<float>&);
template void COJO::eraseBAndZ<double>(const SparseInput<double>&, const std::vector<int>&,
                                       int, SparseErasureState<double>&);
template COJO::Matrix<float> COJO::ldCorrelation<float>(const Sparse<float>&, const Vector<float>&,
                                                        const std::vector<int>&);
template COJO::Matrix<double> COJO::ldCorrelation<double>(const Sparse<double>&, const Vector<double>&,
                                                          const std::vector<int>&);
template double COJO::residualVariance<float>(const Input<float>&, const std::vector<int>&,
                                              const Vector<float>&, const Vector<float>&);
template double COJO::residualVariance<double>(const Input<double>&, const std::vector<int>&,
                                               const Vector<double>&, const Vector<double>&);
template void COJO::joint<float>(const Input<float>&, const std::vector<int>&,
                                 Vector<float>&, Vector<float>&, Vector<float>&);
template void COJO::joint<double>(const Input<double>&, const std::vector<int>&,
                                  Vector<double>&, Vector<double>&, Vector<double>&);
template void COJO::conditional<float>(const Input<float>&, const std::vector<int>&,
                                       const std::vector<int>&, Vector<float>&, Vector<float>&, Vector<float>&);
template void COJO::conditional<double>(const Input<double>&, const std::vector<int>&,
                                        const std::vector<int>&, Vector<double>&, Vector<double>&, Vector<double>&);
template bool COJO::selectEntry<float>(const EntryState<float>&, double);
template bool COJO::selectEntry<double>(const EntryState<double>&, double);
template void COJO::selectBackward<float>(const BackwardState<float>&, double);
template void COJO::selectBackward<double>(const BackwardState<double>&, double);
template void COJO::selectStepwise<float>(const StepwiseState<float>&);
template void COJO::selectStepwise<double>(const StepwiseState<double>&);
template void COJO::writeLd<float>(std::ostream&, const std::vector<std::string>&,
                                   const Matrix<float>&);
template void COJO::writeLd<double>(std::ostream&, const std::vector<std::string>&,
                                    const Matrix<double>&);
