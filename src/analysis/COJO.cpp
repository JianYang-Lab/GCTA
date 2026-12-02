#include "infra/cpu.h"

#include "analysis/COJO.h"

#include "analysis/Distributions.h"

#include "infra/CommFunc.h"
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
        if (!writeAll && !(record.pC < pThreshold)) continue;
        out << record.chr << "\t" << record.snp << "\t" << record.bp << "\t" << record.refA << "\t"
            << record.freq << "\t" << record.beta << "\t" << record.se << "\t" << record.pval << "\t"
            << record.sampleSize << "\t" << record.freqGeno << "\t";
        if (writeAll && record.pC > 1.5) out << "NA\tNA\tNA" << std::endl;
        else out << record.bC << "\t" << record.bCSe << "\t" << record.pC << std::endl;
    }
}

void COJO::writeJoint(std::ostream& out, const std::vector<JointRecord>& records, bool gcAdjusted) {
    out << "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp" << (gcAdjusted ? "_GC" : "")
        << "\tn\tfreq_geno\tbJ\tbJ_se\tpJ" << (gcAdjusted ? "_GC" : "") << "\tLD_r" << std::endl;
    for (size_t i = 0; i < records.size(); i++) {
        const JointRecord& record = records[i];
        out << record.chr << "\t" << record.snp << "\t" << record.bp << "\t" << record.refA << "\t"
            << record.freq << "\t" << record.beta << "\t" << record.se << "\t" << record.pval << "\t"
            << record.sampleSize << "\t" << record.freqGeno << "\t" << record.bJ << "\t" << record.bJSe << "\t"
            << record.pJ << "\t";
        if (i == records.size() - 1) out << 0 << std::endl;
        else out << record.nextLd << std::endl;
    }
}

template <typename Scalar>
void COJO::summaryMoments(const Vector<Scalar>& frequency, const Vector<Scalar>& beta,
                          const Vector<Scalar>& betaSe, const Vector<Scalar>& originalN,
                          const Vector<Scalar>& genotypeVariance, double phenotypicVariance,
                          bool actualGenotypes, Vector<Scalar>& MSX, Vector<Scalar>& Nd) {
    if (actualGenotypes) {
        MSX = genotypeVariance;
        Nd = originalN;
    } else {
        MSX = 2.0 * frequency.array() * (1.0 - frequency.array());
        Nd.resize(frequency.size());
        for (int i = 0; i < static_cast<int>(frequency.size()); i++) {
            Nd[i] = (phenotypicVariance - MSX[i] * beta[i] * beta[i]) /
                        (MSX[i] * betaSe[i] * betaSe[i]) +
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
                       Sparse<Scalar>& ldMatrix, Sparse<Scalar>& B_N, Sparse<Scalar>& B_i,
                       Sparse<Scalar>& B_N_i, Vector<Scalar>& D_N) {
    const int numSamples = input.sampleCount;
    double ld_value = 0.0;
    Vector<Scalar> diagB(indices.size());
    ldMatrix.resize(indices.size(), indices.size());
    B_N.resize(indices.size(), indices.size());
    D_N.resize(indices.size());
    for (int i = 0; i < static_cast<int>(indices.size()); i++) {
        D_N[i] = input.MSX[indices[i]] * input.Nd[indices[i]];
        ldMatrix.startVec(i);
        B_N.startVec(i);
        ldMatrix.insertBack(i, i) = input.MSX_B[indices[i]];
        B_N.insertBack(i, i) = D_N[i];
        diagB[i] = input.MSX_B[indices[i]];
        const Vector<Scalar> x_i = input.readGenotype(indices[i]);
        for (int j = i + 1; j < static_cast<int>(indices.size()); j++) {
            if (input.actualGenotypes ||
                (input.chromosomes[input.include[indices[i]]] == input.chromosomes[input.include[indices[j]]] &&
                 std::abs(input.positions[input.include[indices[i]]] - input.positions[input.include[indices[j]]]) < input.windowSize)) {
                const Vector<Scalar> x_j = input.readGenotype(indices[j]);
                ld_value = x_i.dot(x_j) / static_cast<double>(numSamples);
                ldMatrix.insertBack(j, i) = ld_value;
                B_N.insertBack(j, i) = ld_value * std::min(input.Nd[indices[i]], input.Nd[indices[j]]) *
                                       std::sqrt(input.MSX[indices[i]] * input.MSX[indices[j]] /
                                                 (input.MSX_B[indices[i]] * input.MSX_B[indices[j]]));
            }
        }
    }
    ldMatrix.finalize();
    B_N.finalize();

    Eigen::SimplicialLDLT<Sparse<Scalar>> ldlt_B(ldMatrix);
    if (ldlt_B.vectorD().minCoeff() < 0 ||
        std::sqrt(ldlt_B.vectorD().maxCoeff() / ldlt_B.vectorD().minCoeff()) > 30) return false;
    B_i.resize(indices.size(), indices.size());
    B_i.setIdentity();
    B_i = ldlt_B.solve(B_i).eval();
    if ((1 - Vector<Scalar>::Constant(indices.size(), 1).array() /
                 (diagB.array() * B_i.diagonal().array()))
            .maxCoeff() > input.collinear) return false;
    Eigen::SimplicialLDLT<Sparse<Scalar>> ldlt_B_N(B_N);
    B_N_i.resize(indices.size(), indices.size());
    B_N_i.setIdentity();
    B_N_i = ldlt_B_N.solve(B_N_i).eval();
    return true;
}

template <typename Scalar>
void COJO::initializeZ(const SparseInput<Scalar>& input, const std::vector<int>& indices,
                       Sparse<Scalar>& referenceLd, Sparse<Scalar>& Z_N) {
    const int numSamples = input.sampleCount;
    double ld_value = 0.0;
    referenceLd.resize(indices.size(), input.include.size());
    Z_N.resize(indices.size(), input.include.size());
    for (int j = 0; j < static_cast<int>(input.include.size()); j++) {
        referenceLd.startVec(j);
        Z_N.startVec(j);
        const Vector<Scalar> x_j = input.readGenotype(j);
        for (int i = 0; i < static_cast<int>(indices.size()); i++) {
            if (input.actualGenotypes ||
                (indices[i] != j &&
                 input.chromosomes[input.include[indices[i]]] == input.chromosomes[input.include[j]] &&
                 std::abs(input.positions[input.include[indices[i]]] - input.positions[input.include[j]]) < input.windowSize)) {
                const Vector<Scalar> x_i = input.readGenotype(indices[i]);
                ld_value = x_j.dot(x_i) / static_cast<double>(numSamples);
                referenceLd.insertBack(i, j) = ld_value;
                Z_N.insertBack(i, j) = ld_value * std::min(input.Nd[indices[i]], input.Nd[j]) *
                                       std::sqrt(input.MSX[indices[i]] * input.MSX[j] /
                                                 (input.MSX_B[indices[i]] * input.MSX_B[j]));
            }
        }
    }
    referenceLd.finalize();
    Z_N.finalize();
}

template <typename Scalar>
bool COJO::insertBAndZ(const SparseInput<Scalar>& input, const std::vector<int>& indices,
                       int insertIndex, SparseInsertionState<Scalar>& state) {
    const int numSamples = input.sampleCount;
    double ld_value = 0.0;
    std::vector<int> ix(indices);
    ix.push_back(insertIndex);
    std::stable_sort(ix.begin(), ix.end());
    Sparse<Scalar> B_buf(state.ldMatrix), B_N_buf(state.B_N);
    state.ldMatrix.resize(ix.size(), ix.size());
    state.B_N.resize(ix.size(), ix.size());
    bool get_insert_col = false, get_insert_row = false;
    Vector<Scalar> diagB(ix.size());
    Vector<Scalar> x_i(input.sampleCount), x_j(input.sampleCount);
    for (int j = 0; j < static_cast<int>(ix.size()); j++) {
        state.ldMatrix.startVec(j);
        state.B_N.startVec(j);
        state.ldMatrix.insertBack(j, j) = input.MSX_B[ix[j]];
        state.B_N.insertBack(j, j) = input.MSX[ix[j]] * input.Nd[ix[j]];
        diagB[j] = input.MSX_B[ix[j]];
        if (insertIndex == ix[j]) get_insert_col = true;
        get_insert_row = get_insert_col;
        x_j = input.readGenotype(ix[j]);
        for (int i = j + 1; i < static_cast<int>(ix.size()); i++) {
            if (insertIndex == ix[i]) get_insert_row = true;
            if (insertIndex == ix[j] || insertIndex == ix[i]) {
                if (input.actualGenotypes ||
                    (input.chromosomes[input.include[ix[i]]] == input.chromosomes[input.include[ix[j]]] &&
                     std::abs(input.positions[input.include[ix[i]]] - input.positions[input.include[ix[j]]]) < input.windowSize)) {
                    x_i = input.readGenotype(ix[i]);
                    ld_value = x_i.dot(x_j) / static_cast<double>(numSamples);
                    state.ldMatrix.insertBack(i, j) = ld_value;
                    state.B_N.insertBack(i, j) = ld_value * std::min(input.Nd[ix[i]], input.Nd[ix[j]]) *
                                                 std::sqrt(input.MSX[ix[i]] * input.MSX[ix[j]] /
                                                           (input.MSX_B[ix[i]] * input.MSX_B[ix[j]]));
                }
            } else {
                if (B_buf.coeff(i - get_insert_row, j - get_insert_col) != 0) {
                    state.ldMatrix.insertBack(i, j) = B_buf.coeff(i - get_insert_row, j - get_insert_col);
                    state.B_N.insertBack(i, j) = B_N_buf.coeff(i - get_insert_row, j - get_insert_col);
                }
            }
        }
    }
    state.ldMatrix.finalize();
    state.B_N.finalize();
    Eigen::SimplicialLDLT<Sparse<Scalar>> ldlt_B(state.ldMatrix);
    state.B_i.resize(ix.size(), ix.size());
    state.B_i.setIdentity();
    state.B_i = ldlt_B.solve(state.B_i).eval();
    if (ldlt_B.vectorD().minCoeff() < 0 ||
        std::sqrt(ldlt_B.vectorD().maxCoeff() / ldlt_B.vectorD().minCoeff()) > 30 ||
        (1 - Vector<Scalar>::Constant(ix.size(), 1).array() /
                 (diagB.array() * state.B_i.diagonal().array()))
                .maxCoeff() > input.collinear) {
        state.collinearRemovals++;
        state.ldMatrix = B_buf;
        state.B_N = B_N_buf;
        return false;
    }
    Eigen::SimplicialLDLT<Sparse<Scalar>> ldlt_B_N(state.B_N);
    state.B_N_i.resize(ix.size(), ix.size());
    state.B_N_i.setIdentity();
    state.B_N_i = ldlt_B_N.solve(state.B_N_i).eval();
    state.D_N.resize(ix.size());
    for (int j = 0; j < static_cast<int>(ix.size()); j++) {
        state.D_N[j] = input.MSX[ix[j]] * input.Nd[ix[j]];
    }

    if (state.Z_N.cols() < 1) return true;
    Sparse<Scalar> Z_buf(state.referenceLd), Z_N_buf(state.Z_N);
    state.referenceLd.resize(ix.size(), input.include.size());
    state.Z_N.resize(ix.size(), input.include.size());
    for (int j = 0; j < static_cast<int>(input.include.size()); j++) {
        state.referenceLd.startVec(j);
        state.Z_N.startVec(j);
        get_insert_row = false;
        x_j = input.readGenotype(j);
        for (int i = 0; i < static_cast<int>(ix.size()); i++) {
            if (insertIndex == ix[i]) {
                if (input.actualGenotypes ||
                    (ix[i] != j &&
                     input.chromosomes[input.include[ix[i]]] == input.chromosomes[input.include[j]] &&
                     std::abs(input.positions[input.include[ix[i]]] - input.positions[input.include[j]]) < input.windowSize)) {
                    x_i = input.readGenotype(ix[i]);
                    ld_value = x_j.dot(x_i) / static_cast<double>(numSamples);
                    state.referenceLd.insertBack(i, j) = ld_value;
                    state.Z_N.insertBack(i, j) = ld_value * std::min(input.Nd[ix[i]], input.Nd[j]) *
                                                 std::sqrt(input.MSX[ix[i]] * input.MSX[j] /
                                                           (input.MSX_B[ix[i]] * input.MSX_B[j]));
                }
                get_insert_row = true;
            } else {
                if (Z_buf.coeff(i - get_insert_row, j) != 0) {
                    state.referenceLd.insertBack(i, j) = Z_buf.coeff(i - get_insert_row, j);
                    state.Z_N.insertBack(i, j) = Z_N_buf.coeff(i - get_insert_row, j);
                }
            }
        }
    }
    state.referenceLd.finalize();
    state.Z_N.finalize();
    return true;
}

template <typename Scalar>
void COJO::eraseBAndZ(const SparseInput<Scalar>& input, const std::vector<int>& selectedIndices,
                      int eraseIndex, SparseErasureState<Scalar>& state) {
    Sparse<Scalar> B_buf(state.ldMatrix), B_N_buf(state.B_N);
    state.ldMatrix.resize(selectedIndices.size() - 1, selectedIndices.size() - 1);
    state.B_N.resize(selectedIndices.size() - 1, selectedIndices.size() - 1);
    state.D_N.resize(selectedIndices.size() - 1);
    bool get_insert_col = false, get_insert_row = false;
    for (int j = 0; j < static_cast<int>(selectedIndices.size()); j++) {
        if (eraseIndex == selectedIndices[j]) {
            get_insert_col = true;
            continue;
        }
        state.ldMatrix.startVec(j - get_insert_col);
        state.B_N.startVec(j - get_insert_col);
        state.D_N[j - get_insert_col] = input.MSX[selectedIndices[j]] * input.Nd[selectedIndices[j]];
        get_insert_row = get_insert_col;
        for (int i = j; i < static_cast<int>(selectedIndices.size()); i++) {
            if (eraseIndex == selectedIndices[i]) {
                get_insert_row = true;
                continue;
            }
            if (B_buf.coeff(i, j) != 0) {
                state.ldMatrix.insertBack(i - get_insert_row, j - get_insert_col) = B_buf.coeff(i, j);
                state.B_N.insertBack(i - get_insert_row, j - get_insert_col) = B_N_buf.coeff(i, j);
            }
        }
    }
    state.ldMatrix.finalize();
    state.B_N.finalize();

    if (state.Z_N.cols() < 1) return;

    state.B_i.resize(selectedIndices.size() - 1, selectedIndices.size() - 1);
    state.B_i.setIdentity();
    state.B_N_i.resize(selectedIndices.size() - 1, selectedIndices.size() - 1);
    state.B_N_i.setIdentity();
    if (selectedIndices.size() > 1) {
        Eigen::SimplicialLDLT<Sparse<Scalar>> ldlt_B(state.ldMatrix);
        state.B_i = ldlt_B.solve(state.B_i).eval();
        Eigen::SimplicialLDLT<Sparse<Scalar>> ldlt_B_N(state.B_N);
        state.B_N_i = ldlt_B_N.solve(state.B_N_i).eval();
    }

    if (selectedIndices.size() > 1) {
        Sparse<Scalar> Z_buf(state.referenceLd), Z_N_buf(state.Z_N);
        state.referenceLd.resize(selectedIndices.size() - 1, input.include.size());
        state.Z_N.resize(selectedIndices.size() - 1, input.include.size());
        for (int j = 0; j < static_cast<int>(input.include.size()); j++) {
            state.referenceLd.startVec(j);
            state.Z_N.startVec(j);
            get_insert_row = false;
            for (int i = 0; i < static_cast<int>(selectedIndices.size()); i++) {
                if (eraseIndex == selectedIndices[i]) {
                    get_insert_row = true;
                    continue;
                }
                if (Z_buf.coeff(i, j) != 0) {
                    state.referenceLd.insertBack(i - get_insert_row, j) = Z_buf.coeff(i, j);
                    state.Z_N.insertBack(i - get_insert_row, j) = Z_N_buf.coeff(i, j);
                }
            }
        }
    } else {
        state.referenceLd.resize(0, 0);
        state.Z_N.resize(0, 0);
    }
    state.referenceLd.finalize();
    state.Z_N.finalize();
}

template <typename Scalar>
COJO::Matrix<Scalar> COJO::ldCorrelation(const Sparse<Scalar>& ldMatrix, const Vector<Scalar>& MSX_B,
                                         const std::vector<int>& indices) {
    Vector<Scalar> sd(indices.size());
    for (int i = 0; i < static_cast<int>(indices.size()); i++) sd[i] = std::sqrt(MSX_B[indices[i]]);
    Matrix<Scalar> correlation(indices.size(), indices.size());
    for (int j = 0; j < static_cast<int>(indices.size()); j++) {
        correlation(j, j) = 1.0;
        for (int i = j + 1; i < static_cast<int>(indices.size()); i++) {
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
        variance += input.D_N[k] * jointEffects[k] * marginalEffects[k];
    }
    const double medianSampleSize = CommFunc::median(sampleSizes);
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
    if (input.B_N.cols() < 1) {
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
    effects = input.B_N_i * input.D_N.asDiagonal() * marginal;
    standardErrors = input.B_N_i.diagonal();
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
    if (input.B_N.cols() < 1) {
        if (!input.initializeB(selected)) {
            LOGGER.e(0, "there is a collinearity problem of the given list of SNPs.\nYou can try the option --cojo-slct to remove one of each pair of highly correlated SNPs.");
        }
    }
    if (input.Z_N.cols() < 1) input.initializeZ(selected);

    const int numSnp = selected.size();
    double chisq = 0.0;
    Vector<Scalar> marginal(numSnp), marginalSe(numSnp);
    for (int i = 0; i < numSnp; i++) {
        marginal[i] = input.beta[selected[i]];
        marginalSe[i] = input.betaSe[selected[i]];
    }
    const Vector<Scalar> jointEffects = input.B_N_i * input.D_N.asDiagonal() * marginal;
    if (input.actualGenotypes) input.residualVariance = residualVariance(input, selected, jointEffects, marginal);

    double B2 = 0.0;
    effects = Vector<Scalar>::Zero(remaining.size());
    standardErrors = Vector<Scalar>::Zero(remaining.size());
    pvalues = Vector<Scalar>::Constant(remaining.size(), 2.0);
    Vector<Scalar> Z_Bi(numSnp), Z_Bi_buf(numSnp);
    const double cutoff = 1e-10 * input.phenotypicVariance;
    for (int i = 0; i < static_cast<int>(remaining.size()); i++) {
        const int j = remaining[i];
        B2 = input.MSX[j] * input.Nd[j];
        if (!CommFunc::FloatEqual(B2, 0.0)) {
            Z_Bi = input.Z_N.col(j).transpose() * input.B_N_i;
            Z_Bi_buf = input.referenceLd.col(j).transpose() * input.B_i;
            if (input.referenceLd.col(j).dot(Z_Bi_buf) / input.MSX_B[j] < input.collinear) {
                effects[i] = input.beta[j] - Z_Bi.cwiseProduct(input.D_N).dot(marginal) / B2;
                standardErrors[i] = 1 / B2;
            }
        }
        if (input.actualGenotypes) {
            standardErrors[i] *= input.residualVariance - (B2 * effects[i] * input.beta[j]) / (input.Nd[j] - numSnp - 1);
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
    for (int i = 0; i < static_cast<int>(state.pvalues.size()); i++) pvalueBuffer[i] = state.pvalues[i];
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
        for (int i = 0; i < static_cast<int>(state.pvalues.size()); i++) pvalueBuffer[i] = state.pvalues[i];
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

    for (i = 0; i < static_cast<int>(state.remaining.size()); i++) {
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
            for (i = 0; i < static_cast<int>(state.remaining.size()); i++) {
                chisq.push_back(state.marginalChisq[state.remaining[i]]);
            }
            int max_chisq_index = static_cast<int>(
                std::max_element(chisq.begin(), chisq.end()) - chisq.begin());
            if (state.marginalPvalues[state.remaining[max_chisq_index]] >= state.pCutoff) {
                break;
            } else {
                state.selected.push_back(state.remaining[max_chisq_index]);
            }
            state.remaining.erase(state.remaining.begin() + max_chisq_index);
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
