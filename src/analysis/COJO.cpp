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
#include <vector>

template<typename Scalar>
bool COJO::initializeB(const SparseInput<Scalar> &input, const std::vector<int> &indices,
                       Sparse<Scalar> &B, Sparse<Scalar> &B_N, Sparse<Scalar> &B_i,
                       Sparse<Scalar> &B_N_i, Vector<Scalar> &D_N) {
    const int n = input.sampleCount;
    double d_buf = 0.0;
    Vector<Scalar> diagB(indices.size());
    B.resize(indices.size(), indices.size());
    B_N.resize(indices.size(), indices.size());
    D_N.resize(indices.size());
    for(int i = 0; i < static_cast<int>(indices.size()); i++) {
        D_N[i] = input.MSX[indices[i]] * input.Nd[indices[i]];
        B.startVec(i);
        B_N.startVec(i);
        B.insertBack(i, i) = input.MSX_B[indices[i]];
        B_N.insertBack(i, i) = D_N[i];
        diagB[i] = input.MSX_B[indices[i]];
        const Vector<Scalar> x_i = input.readGenotype(indices[i]);
        for(int j = i + 1; j < static_cast<int>(indices.size()); j++) {
            if(input.actualGenotypes ||
               (input.chromosomes[input.include[indices[i]]] == input.chromosomes[input.include[indices[j]]] &&
                std::abs(input.positions[input.include[indices[i]]] - input.positions[input.include[indices[j]]]) < input.windowSize)) {
                const Vector<Scalar> x_j = input.readGenotype(indices[j]);
                d_buf = x_i.dot(x_j) / static_cast<double>(n);
                B.insertBack(j, i) = d_buf;
                B_N.insertBack(j, i) = d_buf * std::min(input.Nd[indices[i]], input.Nd[indices[j]]) *
                    std::sqrt(input.MSX[indices[i]] * input.MSX[indices[j]] /
                              (input.MSX_B[indices[i]] * input.MSX_B[indices[j]]));
            }
        }
    }
    B.finalize();
    B_N.finalize();

    Eigen::SimplicialLDLT<Sparse<Scalar>> ldlt_B(B);
    if(ldlt_B.vectorD().minCoeff() < 0 ||
       std::sqrt(ldlt_B.vectorD().maxCoeff() / ldlt_B.vectorD().minCoeff()) > 30) return false;
    B_i.resize(indices.size(), indices.size());
    B_i.setIdentity();
    B_i = ldlt_B.solve(B_i).eval();
    if((1 - Vector<Scalar>::Constant(indices.size(), 1).array() /
        (diagB.array() * B_i.diagonal().array())).maxCoeff() > input.collinear) return false;
    Eigen::SimplicialLDLT<Sparse<Scalar>> ldlt_B_N(B_N);
    B_N_i.resize(indices.size(), indices.size());
    B_N_i.setIdentity();
    B_N_i = ldlt_B_N.solve(B_N_i).eval();
    return true;
}

template<typename Scalar>
void COJO::initializeZ(const SparseInput<Scalar> &input, const std::vector<int> &indices,
                       Sparse<Scalar> &Z, Sparse<Scalar> &Z_N) {
    const int n = input.sampleCount;
    double d_buf = 0.0;
    Z.resize(indices.size(), input.include.size());
    Z_N.resize(indices.size(), input.include.size());
    for(int j = 0; j < static_cast<int>(input.include.size()); j++) {
        Z.startVec(j);
        Z_N.startVec(j);
        const Vector<Scalar> x_j = input.readGenotype(j);
        for(int i = 0; i < static_cast<int>(indices.size()); i++) {
            if(input.actualGenotypes ||
               (indices[i] != j &&
                input.chromosomes[input.include[indices[i]]] == input.chromosomes[input.include[j]] &&
                std::abs(input.positions[input.include[indices[i]]] - input.positions[input.include[j]]) < input.windowSize)) {
                const Vector<Scalar> x_i = input.readGenotype(indices[i]);
                d_buf = x_j.dot(x_i) / static_cast<double>(n);
                Z.insertBack(i, j) = d_buf;
                Z_N.insertBack(i, j) = d_buf * std::min(input.Nd[indices[i]], input.Nd[j]) *
                    std::sqrt(input.MSX[indices[i]] * input.MSX[j] /
                              (input.MSX_B[indices[i]] * input.MSX_B[j]));
            }
        }
    }
    Z.finalize();
    Z_N.finalize();
}

template<typename Scalar>
COJO::Matrix<Scalar> COJO::ldCorrelation(const Sparse<Scalar> &B, const Vector<Scalar> &MSX_B,
                                         const std::vector<int> &indices) {
    Vector<Scalar> sd(indices.size());
    for(int i = 0; i < static_cast<int>(indices.size()); i++) sd[i] = std::sqrt(MSX_B[indices[i]]);
    Matrix<Scalar> correlation(indices.size(), indices.size());
    for(int j = 0; j < static_cast<int>(indices.size()); j++) {
        correlation(j, j) = 1.0;
        for(int i = j + 1; i < static_cast<int>(indices.size()); i++) {
            correlation(i, j) = correlation(j, i) = B.coeff(i, j) / sd[i] / sd[j];
        }
    }
    return correlation;
}

template<typename Scalar>
double COJO::residualVariance(const Input<Scalar> &input, const std::vector<int> &selected,
                              const Vector<Scalar> &jointEffects, const Vector<Scalar> &marginalEffects) {
    double variance = 0.0;
    const int n = jointEffects.size();
    std::vector<double> sampleSizes(n);
    for(int k = 0; k < n; k++) {
        sampleSizes[k] = input.Nd[selected[k]];
        variance += input.D_N[k] * jointEffects[k] * marginalEffects[k];
    }
    const double medianSampleSize = CommFunc::median(sampleSizes);
    if(medianSampleSize - n < 1) {
        LOGGER.e(0, "no degree of freedom is left for the residues. The model is over-fitted. Please specify a more stringent p-value cut-off.");
    }
    variance = ((medianSampleSize - 1) * input.phenotypicVariance - variance) / (medianSampleSize - n);
    if(variance <= 0.0) {
        LOGGER.e(0, "residual variance is out of boundary. The model is over-fitted. Please specify a more stringent p-value cut-off.");
    }
    return variance;
}

template<typename Scalar>
void COJO::joint(const Input<Scalar> &input, const std::vector<int> &indices,
                 Vector<Scalar> &effects, Vector<Scalar> &standardErrors, Vector<Scalar> &pvalues) {
    if(input.B_N.cols() < 1) {
        if(!input.initializeB(indices)) {
            LOGGER.e(0, "there is a collinearity problem of the given list of SNPs.\nYou can try the option --cojo-slct to remove one of each pair of highly correlated SNPs.");
        }
    }

    const int n = indices.size();
    double chisq = 0.0;
    Vector<Scalar> marginal(n);
    for(int i = 0; i < n; i++) marginal[i] = input.beta[indices[i]];
    effects.resize(n);
    standardErrors.resize(n);
    pvalues.resize(n);
    effects = input.B_N_i * input.D_N.asDiagonal() * marginal;
    standardErrors = input.B_N_i.diagonal();
    pvalues = Vector<Scalar>::Ones(n);
    if(input.actualGenotypes) input.residualVariance = residualVariance(input, indices, effects, marginal);
    standardErrors *= input.residualVariance;
    for(int i = 0; i < n; i++) {
        if(standardErrors[i] > 1.0e-30) {
            standardErrors[i] = std::sqrt(standardErrors[i]);
            chisq = effects[i] / standardErrors[i];
            if(input.gc > 0) pvalues[i] = Distributions::chiSquareUpperSentinel(chisq * chisq / input.gc, 1);
            else pvalues[i] = Distributions::chiSquareUpperSentinel(chisq * chisq, 1);
        } else {
            effects[i] = 0.0;
            standardErrors[i] = 0.0;
        }
    }
}

template<typename Scalar>
void COJO::conditional(const Input<Scalar> &input, const std::vector<int> &selected,
                       const std::vector<int> &remaining, Vector<Scalar> &effects,
                       Vector<Scalar> &standardErrors, Vector<Scalar> &pvalues) {
    if(selected.size() < 1) LOGGER.e(0, "Warning, this should not happend");
    if(input.B_N.cols() < 1) {
        if(!input.initializeB(selected)) {
            LOGGER.e(0, "there is a collinearity problem of the given list of SNPs.\nYou can try the option --cojo-slct to remove one of each pair of highly correlated SNPs.");
        }
    }
    if(input.Z_N.cols() < 1) input.initializeZ(selected);

    const int n = selected.size();
    double chisq = 0.0;
    Vector<Scalar> marginal(n), marginalSe(n);
    for(int i = 0; i < n; i++) {
        marginal[i] = input.beta[selected[i]];
        marginalSe[i] = input.betaSe[selected[i]];
    }
    const Vector<Scalar> jointEffects = input.B_N_i * input.D_N.asDiagonal() * marginal;
    if(input.actualGenotypes) input.residualVariance = residualVariance(input, selected, jointEffects, marginal);

    double B2 = 0.0;
    effects = Vector<Scalar>::Zero(remaining.size());
    standardErrors = Vector<Scalar>::Zero(remaining.size());
    pvalues = Vector<Scalar>::Constant(remaining.size(), 2.0);
    Vector<Scalar> Z_Bi(n), Z_Bi_buf(n);
    const double cutoff = 1e-10 * input.phenotypicVariance;
    for(int i = 0; i < static_cast<int>(remaining.size()); i++) {
        const int j = remaining[i];
        B2 = input.MSX[j] * input.Nd[j];
        if(!CommFunc::FloatEqual(B2, 0.0)) {
            Z_Bi = input.Z_N.col(j).transpose() * input.B_N_i;
            Z_Bi_buf = input.Z.col(j).transpose() * input.B_i;
            if(input.Z.col(j).dot(Z_Bi_buf) / input.MSX_B[j] < input.collinear) {
                effects[i] = input.beta[j] - Z_Bi.cwiseProduct(input.D_N).dot(marginal) / B2;
                standardErrors[i] = 1 / B2;
            }
        }
        if(input.actualGenotypes) {
            standardErrors[i] *= input.residualVariance - (B2 * effects[i] * input.beta[j]) / (input.Nd[j] - n - 1);
        } else {
            standardErrors[i] *= input.residualVariance;
        }
        if(standardErrors[i] > cutoff) {
            standardErrors[i] = std::sqrt(standardErrors[i]);
            chisq = effects[i] / standardErrors[i];
            if(input.gc > 0) pvalues[i] = Distributions::chiSquareUpperSentinel(chisq * chisq / input.gc, 1);
            else pvalues[i] = Distributions::chiSquareUpperSentinel(chisq * chisq, 1);
        }
    }
}

template bool COJO::initializeB<float>(const SparseInput<float> &, const std::vector<int> &,
    Sparse<float> &, Sparse<float> &, Sparse<float> &, Sparse<float> &, Vector<float> &);
template bool COJO::initializeB<double>(const SparseInput<double> &, const std::vector<int> &,
    Sparse<double> &, Sparse<double> &, Sparse<double> &, Sparse<double> &, Vector<double> &);
template void COJO::initializeZ<float>(const SparseInput<float> &, const std::vector<int> &,
    Sparse<float> &, Sparse<float> &);
template void COJO::initializeZ<double>(const SparseInput<double> &, const std::vector<int> &,
    Sparse<double> &, Sparse<double> &);
template COJO::Matrix<float> COJO::ldCorrelation<float>(const Sparse<float> &, const Vector<float> &,
    const std::vector<int> &);
template COJO::Matrix<double> COJO::ldCorrelation<double>(const Sparse<double> &, const Vector<double> &,
    const std::vector<int> &);
template double COJO::residualVariance<float>(const Input<float> &, const std::vector<int> &,
    const Vector<float> &, const Vector<float> &);
template double COJO::residualVariance<double>(const Input<double> &, const std::vector<int> &,
    const Vector<double> &, const Vector<double> &);
template void COJO::joint<float>(const Input<float> &, const std::vector<int> &,
    Vector<float> &, Vector<float> &, Vector<float> &);
template void COJO::joint<double>(const Input<double> &, const std::vector<int> &,
    Vector<double> &, Vector<double> &, Vector<double> &);
template void COJO::conditional<float>(const Input<float> &, const std::vector<int> &,
    const std::vector<int> &, Vector<float> &, Vector<float> &, Vector<float> &);
template void COJO::conditional<double>(const Input<double> &, const std::vector<int> &,
    const std::vector<int> &, Vector<double> &, Vector<double> &, Vector<double> &);
