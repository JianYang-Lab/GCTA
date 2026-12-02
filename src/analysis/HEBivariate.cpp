#include "infra/cpu.h"

#include "analysis/HEBivariate.h"

#include "analysis/Distributions.h"
#include "analysis/HERegression.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <ios>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

template <typename Scalar>
HEBivariate::Layout<Scalar> HEBivariate::alignPhenotypes(
    const std::vector<std::string>& commonIds,
    const std::vector<std::string>& phenotypeIds,
    const std::vector<std::vector<std::string>>& phenotypeValues,
    int selectedTrait, int secondTrait,
    const std::vector<std::string>& grmIds) {
    Layout<Scalar> layout;
    layout.firstPhenotype = HERegression::Vector<Scalar>::Zero(commonIds.size());
    layout.secondPhenotype = HERegression::Vector<Scalar>::Zero(commonIds.size());

    std::vector<int> phenotypeKeep;
    match_legacy_ids(commonIds, phenotypeIds, phenotypeKeep);

    std::vector<std::string> firstIds;
    std::vector<std::string> secondIds;
    unsigned long n1 = 0, n2 = 0;
    for (std::size_t i = 0; i < phenotypeKeep.size(); i++) {
        const int index = phenotypeKeep[i];
        const std::string& first = phenotypeValues[index][selectedTrait - 1];
        if (first != "NA" && first != "-9") {
            firstIds.push_back(commonIds[i]);
            layout.firstPhenotype[n1++] = atof(first.c_str());
        }
        const std::string& second = phenotypeValues[index][secondTrait - 1];
        if (second != "NA" && second != "-9") {
            secondIds.push_back(commonIds[i]);
            layout.secondPhenotype[n2++] = atof(second.c_str());
        }
    }
    layout.firstPhenotype.conservativeResize(n1);
    layout.secondPhenotype.conservativeResize(n2);

    LOGGER << layout.firstPhenotype.size() << " non-missing phenotypes for trait #1 and "
           << layout.secondPhenotype.size() << " for trait #2" << std::endl;
    if (layout.firstPhenotype.size() == 0) LOGGER.e(0, "no non-missing phenotypes for trait 1.");
    if (layout.secondPhenotype.size() == 0) LOGGER.e(0, "no non-missing phenotypes for trait 2.");

    match_legacy_ids(firstIds, grmIds, layout.firstGrmKeep);
    match_legacy_ids(secondIds, grmIds, layout.secondGrmKeep);
    return layout;
}

template <typename Scalar>
void HEBivariate::run(const Input<Scalar>& input) {
    using HERegression::Matrix;
    using HERegression::Vector;

    const unsigned long n1 = input.firstPhenotype.size();
    const unsigned long n2 = input.secondPhenotype.size();
    const int componentCount = input.readers.size();
    const int termCount = componentCount + 1;
    Vector<Scalar> y1 = input.firstPhenotype;
    Vector<Scalar> y2 = input.secondPhenotype;

    LOGGER << "\nPerforming Haseman-Elston regression ...\n"
           << std::endl;
    LOGGER << "Standardising the phenotype ..." << std::endl;
    y1.array() -= y1.mean();
    y2.array() -= y2.mean();
    y1.array() /= std::sqrt(y1.squaredNorm() / (n1 - 1.0));
    y2.array() /= std::sqrt(y2.squaredNorm() / (n2 - 1.0));

    std::vector<Matrix<Scalar>> lhs(3);
    std::vector<Vector<Scalar>> rhs(3);
    std::vector<std::vector<Matrix<Scalar>>> lhsJk(3);
    std::vector<std::vector<Vector<Scalar>>> rhsJk(3);
    const unsigned long minn = std::min(n1, n2);
    const unsigned long maxn = std::max(n1, n2);
    const std::vector<unsigned long> nObs = {n1 * (n1 - 1) / 2, n2 * (n2 - 1) / 2, n1 * n2};
    const std::vector<unsigned long> nJk = {n1, n2, minn};
    double zScore = 0.0;
    std::vector<double> totalSS = {0.0, 0.0, 0.0};
    for (int t = 0; t < 3; t++) {
        lhs[t].setZero(termCount, termCount);
        lhs[t](0, 0) = nObs[t];
        rhs[t].setZero(termCount);
        lhsJk[t].resize(nJk[t]);
        rhsJk[t].resize(nJk[t]);
    }

    for (unsigned long i = 0; i < n1; i++) {
        lhsJk[0][i].setZero(termCount, termCount);
        lhsJk[0][i](0, 0) = n1 - 1;
        rhsJk[0][i].setZero(termCount);
        for (unsigned long j = 0; j < i; j++) {
            zScore = y1[i] * y1[j];
            rhs[0][0] += zScore;
            rhsJk[0][i][0] += zScore;
            rhsJk[0][j][0] += zScore;
            totalSS[0] += zScore * zScore;
        }
    }
    for (unsigned long i = 0; i < n2; i++) {
        lhsJk[1][i].setZero(termCount, termCount);
        lhsJk[1][i](0, 0) = n2 - 1;
        rhsJk[1][i].setZero(termCount);
        for (unsigned long j = 0; j < i; j++) {
            zScore = y2[i] * y2[j];
            rhs[1][0] += zScore;
            rhsJk[1][i][0] += zScore;
            rhsJk[1][j][0] += zScore;
            totalSS[1] += zScore * zScore;
        }
    }

    Vector<Scalar>* ymin = minn == n1 ? &y1 : &y2;
    Vector<Scalar>* ymax = maxn == n1 ? &y1 : &y2;
    for (unsigned long i = 0; i < minn; i++) {
        lhsJk[2][i].setZero(termCount, termCount);
        lhsJk[2][i](0, 0) = n1 + n2 - 1;
        rhsJk[2][i].setZero(termCount);
    }
    for (unsigned long i = 0; i < minn; i++) {
        for (unsigned long j = 0; j < maxn; j++) {
            zScore = (*ymin)[i] * (*ymax)[j];
            rhs[2][0] += zScore;
            if (j < minn) {
                rhsJk[2][i][0] += zScore;
                rhsJk[2][j][0] += zScore;
            }
            if (i == j) rhsJk[2][i][0] -= zScore;
            totalSS[2] += zScore * zScore;
        }
    }

    LOGGER << "Constructing ordinary least squares equations ..." << std::endl;
    Vector<Scalar> aij(componentCount);
    float genotype_value = 0.0;
    float lhsValue = 0.0f;
    float rhsValue = 0.0f;
    long t1i = 0, t2i = 0, t12i = 0, t21i = 0;
    long t1j = 0, t2j = 0, t12j = 0, t21j = 0;
    unsigned long count[] = {0, 0, 0};
    for (int i = 0; i < input.grmIndividuals; i++) {
        t1j = t2j = t12j = t21j = 0;
        for (int j = 0; j <= i; j++) {
            for (int k = 0; k < componentCount; k++) {
                genotype_value = input.readers[k]();
                if (i == j) continue;

                if (i == input.firstGrmKeep[t1i] && j == input.firstGrmKeep[t1j]) {
                    aij[k] = genotype_value;
                    const int rowIndex = k + 1;
                    lhs[0](0, rowIndex) = lhs[0](rowIndex, 0) += aij[k];
                    lhsJk[0][t1i](0, rowIndex) = lhsJk[0][t1i](rowIndex, 0) += aij[k];
                    lhsJk[0][t1j](0, rowIndex) = lhsJk[0][t1j](rowIndex, 0) += aij[k];
                    for (int l = 0; l <= k; l++) {
                        const int colIndex = l + 1;
                        lhsValue = aij[k] * aij[l];
                        lhs[0](colIndex, rowIndex) = lhs[0](rowIndex, colIndex) += lhsValue;
                        lhsJk[0][t1i](colIndex, rowIndex) = lhsJk[0][t1i](rowIndex, colIndex) += lhsValue;
                        lhsJk[0][t1j](colIndex, rowIndex) = lhsJk[0][t1j](rowIndex, colIndex) += lhsValue;
                    }
                    rhsValue = aij[k] * y1[t1i] * y1[t1j];
                    rhs[0][rowIndex] += rhsValue;
                    rhsJk[0][t1i][rowIndex] += rhsValue;
                    rhsJk[0][t1j][rowIndex] += rhsValue;
                    if (k == componentCount - 1) {
                        ++t1j;
                        ++count[0];
                    }
                }

                if (i == input.secondGrmKeep[t2i] && j == input.secondGrmKeep[t2j]) {
                    aij[k] = genotype_value;
                    const int rowIndex = k + 1;
                    lhs[1](0, rowIndex) = lhs[1](rowIndex, 0) += aij[k];
                    lhsJk[1][t2i](0, rowIndex) = lhsJk[1][t2i](rowIndex, 0) += aij[k];
                    lhsJk[1][t2j](0, rowIndex) = lhsJk[1][t2j](rowIndex, 0) += aij[k];
                    for (int l = 0; l <= k; l++) {
                        const int colIndex = l + 1;
                        lhsValue = aij[k] * aij[l];
                        lhs[1](colIndex, rowIndex) = lhs[1](rowIndex, colIndex) += lhsValue;
                        lhsJk[1][t2i](colIndex, rowIndex) = lhsJk[1][t2i](rowIndex, colIndex) += lhsValue;
                        lhsJk[1][t2j](colIndex, rowIndex) = lhsJk[1][t2j](rowIndex, colIndex) += lhsValue;
                    }
                    rhsValue = aij[k] * y2[t2i] * y2[t2j];
                    rhs[1][rowIndex] += rhsValue;
                    rhsJk[1][t2i][rowIndex] += rhsValue;
                    rhsJk[1][t2j][rowIndex] += rhsValue;
                    if (k == componentCount - 1) {
                        ++t2j;
                        ++count[1];
                    }
                }

                if (i == input.firstGrmKeep[t12i] && j == input.secondGrmKeep[t21j]) {
                    aij[k] = genotype_value;
                    const int rowIndex = k + 1;
                    lhs[2](0, rowIndex) = lhs[2](rowIndex, 0) += aij[k];
                    if (t12i < static_cast<long>(minn) && t21j < static_cast<long>(minn)) {
                        lhsJk[2][t12i](0, rowIndex) = lhsJk[2][t12i](rowIndex, 0) += aij[k];
                        lhsJk[2][t21j](0, rowIndex) = lhsJk[2][t21j](rowIndex, 0) += aij[k];
                    }
                    if (t12i == t21j) {
                        lhsJk[2][t12i](0, rowIndex) = lhsJk[2][t12i](rowIndex, 0) -= aij[k];
                    }
                    for (int l = 0; l <= k; l++) {
                        const int colIndex = l + 1;
                        lhsValue = aij[k] * aij[l];
                        lhs[2](colIndex, rowIndex) = lhs[2](rowIndex, colIndex) += lhsValue;
                        if (t12i < static_cast<long>(minn) && t21j < static_cast<long>(minn)) {
                            lhsJk[2][t12i](colIndex, rowIndex) = lhsJk[2][t12i](rowIndex, colIndex) += lhsValue;
                            lhsJk[2][t21j](colIndex, rowIndex) = lhsJk[2][t21j](rowIndex, colIndex) += lhsValue;
                        }
                        if (t12i == t21j) {
                            lhsJk[2][t12i](colIndex, rowIndex) = lhsJk[2][t12i](rowIndex, colIndex) -= lhsValue;
                        }
                    }
                    rhsValue = aij[k] * y1[t12i] * y2[t21j];
                    rhs[2][rowIndex] += rhsValue;
                    if (t12i < static_cast<long>(minn) && t21j < static_cast<long>(minn)) {
                        rhsJk[2][t12i][rowIndex] += rhsValue;
                        rhsJk[2][t21j][rowIndex] += rhsValue;
                    }
                    if (t12i == t21j) {
                        rhsJk[2][t12i][rowIndex] -= rhsValue;
                    }
                    if (k == componentCount - 1) {
                        ++t21j;
                        ++count[2];
                    }
                } else if (i == input.secondGrmKeep[t21i] && j == input.firstGrmKeep[t12j]) {
                    aij[k] = genotype_value;
                    const int rowIndex = k + 1;
                    lhs[2](0, rowIndex) = lhs[2](rowIndex, 0) += aij[k];
                    if (t21i < static_cast<long>(minn) && t12j < static_cast<long>(minn)) {
                        lhsJk[2][t12j](0, rowIndex) = lhsJk[2][t12j](rowIndex, 0) += aij[k];
                        lhsJk[2][t21i](0, rowIndex) = lhsJk[2][t21i](rowIndex, 0) += aij[k];
                    }
                    if (t21i == t12j) {
                        lhsJk[2][t12j](0, rowIndex) = lhsJk[2][t12j](rowIndex, 0) -= aij[k];
                    }
                    for (int l = 0; l <= k; l++) {
                        const int colIndex = l + 1;
                        lhsValue = aij[k] * aij[l];
                        lhs[2](colIndex, rowIndex) = lhs[2](rowIndex, colIndex) += lhsValue;
                        if (t21i < static_cast<long>(minn) && t12j < static_cast<long>(minn)) {
                            lhsJk[2][t12j](colIndex, rowIndex) = lhsJk[2][t12j](rowIndex, colIndex) += lhsValue;
                            lhsJk[2][t21i](colIndex, rowIndex) = lhsJk[2][t21i](rowIndex, colIndex) += lhsValue;
                        }
                        if (t21i == t12j) {
                            lhsJk[2][t12j](colIndex, rowIndex) = lhsJk[2][t12j](rowIndex, colIndex) -= lhsValue;
                        }
                    }
                    rhsValue = aij[k] * y1[t12j] * y2[t21i];
                    rhs[2][rowIndex] += rhsValue;
                    if (t21i < static_cast<long>(minn) && t12j < static_cast<long>(minn)) {
                        rhsJk[2][t12j][rowIndex] += rhsValue;
                        rhsJk[2][t21i][rowIndex] += rhsValue;
                    }
                    if (t21i == t12j) {
                        rhsJk[2][t12j][rowIndex] -= rhsValue;
                    }
                    if (k == componentCount - 1) {
                        ++t12j;
                        ++count[2];
                    }
                }
            }
        }

        if (i == input.firstGrmKeep[t1i] && t1i < static_cast<long>(n1) - 1) ++t1i;
        if (i == input.secondGrmKeep[t2i] && t2i < static_cast<long>(n2) - 1) ++t2i;
        if (i == input.firstGrmKeep[t12i]) ++t12i;
        if (i == input.secondGrmKeep[t21i]) ++t21i;
    }

    LOGGER << "\n length of covariates:" << std::endl;
    LOGGER << "\t trait1:  " << count[0] << std::endl;
    LOGGER << "\t trait2:  " << count[1] << std::endl;
    LOGGER << "\t trait12: " << count[2] << std::endl;
    input.closeInputs();

    Matrix<Scalar> lhsAll;
    lhsAll.setZero(3 * termCount, 3 * termCount);
    lhsAll.topLeftCorner(termCount, termCount) = lhs[0];
    lhsAll.block(termCount, termCount, termCount, termCount) = lhs[1];
    lhsAll.bottomRightCorner(termCount, termCount) = lhs[2];
    LOGGER << "\nLeft-hand side of OLS equations (X'X)\n"
           << lhsAll << std::endl
           << std::endl;

    std::vector<Matrix<Scalar>> invLhs(3);
    std::vector<Vector<Scalar>> beta(3);
    std::vector<Vector<Scalar>> se(3);
    std::vector<Vector<Scalar>> pval(3);
    std::vector<double> vare(3);
    std::vector<unsigned long> df(3);
    Vector<Scalar> kvec;
    kvec.setOnes(termCount);
    kvec[0] = 0.0;
    std::vector<double> betaSum(3);
    std::vector<double> seSum(3);
    std::vector<double> pvalSum(3);
    for (int t = 0; t < 3; t++) {
        invLhs[t] = lhs[t].inverse();
        beta[t] = invLhs[t] * rhs[t];
        const double sse = totalSS[t] - beta[t].dot(rhs[t]);
        df[t] = nObs[t] - termCount;
        vare[t] = sse / df[t];
        se[t] = (invLhs[t].diagonal() * vare[t]).array().sqrt();
        const Vector<Scalar> tstat = (beta[t].array() / se[t].array()).abs();
        pval[t].setZero(termCount);
        for (int i = 0; i < termCount; i++) {
            pval[t][i] = Distributions::studentT(df[t], tstat[i], true);
        }
        betaSum[t] = kvec.dot(beta[t]);
        seSum[t] = std::sqrt((kvec.transpose() * invLhs[t] * kvec * vare[t])(0, 0));
        pvalSum[t] = Distributions::studentT(df[t], std::fabs(betaSum[t] / seSum[t]), true);
    }

    std::vector<Matrix<Scalar>> betaJk(3);
    std::vector<Vector<Scalar>> seJk(3);
    std::vector<Vector<Scalar>> pvalJk(3);
    std::vector<Vector<Scalar>> betaSumJk(3);
    std::vector<double> seSumJk(3);
    std::vector<double> pvalSumJk(3);
    Matrix<Scalar> invLhsi;
    for (int t = 0; t < 3; t++) {
        betaJk[t].setZero(nJk[t], termCount);
        for (unsigned long i = 0; i < nJk[t]; i++) {
            invLhsi = (lhs[t] - lhsJk[t][i]).inverse();
            betaJk[t].row(i) = invLhsi * (rhs[t] - rhsJk[t][i]);
        }
        const Vector<Scalar> ones = Vector<Scalar>::Ones(nJk[t]);
        const Vector<Scalar> betaMeanJk = betaJk[t].colwise().mean();
        seJk[t] = (betaJk[t] - ones * betaMeanJk.transpose()).colwise().squaredNorm();
        seJk[t] *= (nJk[t] - 1) / static_cast<double>(nJk[t]);
        seJk[t] = seJk[t].array().sqrt();

        betaSumJk[t] = betaJk[t].transpose().colwise().sum();
        betaSumJk[t] -= betaJk[t].col(0);
        const double betaSumMeanJk = betaSumJk[t].mean();
        seSumJk[t] = (betaSumJk[t].array() - betaSumMeanJk).matrix().squaredNorm();
        seSumJk[t] = std::sqrt((nJk[t] - 1) / static_cast<double>(nJk[t]) * seSumJk[t]);

        const Vector<Scalar> tstat = (betaMeanJk.array() / seJk[t].array()).abs();
        pvalJk[t].setZero(termCount);
        for (int i = 0; i < termCount; i++) {
            pvalJk[t][i] = Distributions::studentT(df[t], tstat[i], true);
        }
        pvalSumJk[t] = Distributions::studentT(df[t], std::fabs(betaSumMeanJk / seSumJk[t]), true);
    }

    std::vector<double> rG(componentCount);
    std::vector<double> rGSe(componentCount);
    std::vector<double> rGSeJk(componentCount);
    double v1 = 0.0, v2 = 0.0, covariance = 0.0;
    double varV1 = 0.0, varV2 = 0.0, varC = 0.0;
    for (int i = 0; i < componentCount; i++) {
        v1 = beta[0][i + 1];
        v2 = beta[1][i + 1];
        covariance = beta[2][i + 1];
        varV1 = se[0][i + 1] * se[0][i + 1];
        varV2 = se[1][i + 1] * se[1][i + 1];
        varC = se[2][i + 1] * se[2][i + 1];
        rG[i] = covariance / std::sqrt(v1 * v2);
        rGSe[i] = std::sqrt(rG[i] * rG[i] * (varC / (covariance * covariance) + varV1 / (4 * v1 * v1) + varV2 / (4 * v2 * v2)));

        const Vector<Scalar> rgJk = betaJk[2].col(i + 1).head(minn).array() /
                                    (betaJk[0].col(i + 1).head(minn).array() * betaJk[1].col(i + 1).head(minn).array()).sqrt();
        rGSeJk[i] = (rgJk.array() - rgJk.mean()).matrix().squaredNorm();
        rGSeJk[i] = std::sqrt((minn - 1) / static_cast<double>(minn) * rGSeJk[i]);
    }
    v1 = betaSum[0];
    v2 = betaSum[1];
    covariance = betaSum[2];
    varV1 = seSum[0] * seSum[0];
    varV2 = seSum[1] * seSum[1];
    varC = seSum[2] * seSum[2];
    const double rGSum = covariance / std::sqrt(v1 * v2);
    const double rGSumSe = std::sqrt(rGSum * rGSum * (varC / (covariance * covariance) + varV1 / (4 * v1 * v1) + varV2 / (4 * v2 * v2)));
    const Vector<Scalar> rgJk = betaSumJk[2].head(minn).array() /
                                (betaSumJk[0].head(minn).array() * betaSumJk[1].head(minn).array()).sqrt();
    double rGSumSeJk = (rgJk.array() - rgJk.mean()).matrix().squaredNorm();
    rGSumSeJk = std::sqrt((minn - 1) / static_cast<double>(minn) * rGSumSeJk);

    LOGGER << "\nJackknife sampling variance/covariance of the estimates of heritability:" << std::endl;
    Matrix<Scalar> betaGJk(minn, 3 * componentCount);
    int column = 0;
    for (int i = 0; i < componentCount; i++) {
        for (int t = 0; t < 3; t++) {
            betaGJk.col(column++) = betaJk[t].col(i + 1);
        }
    }
    const Matrix<Scalar> centered = betaGJk.rowwise() - betaGJk.colwise().mean();
    Matrix<Scalar> varcov = (centered.adjoint() * centered) / static_cast<double>(minn);
    varcov *= static_cast<double>(minn - 1);
    LOGGER << varcov << std::endl
           << std::endl;

    const std::vector<int> traitIds = {1, 2, 12};
    const std::vector<std::string> traitCodes = {"V", "V", "C"};
    std::stringstream output;
    output << "\nHE-CP\n";
    output << std::left << std::setw(20) << "Coefficient" << std::setw(16) << "Estimate"
           << std::setw(16) << "SE_OLS" << std::setw(16) << "SE_Jackknife"
           << std::setw(16) << "P_OLS" << std::setw(16) << "P_Jackknife" << std::endl;
    for (int t = 0; t < 3; t++) {
        std::stringstream name;
        name << "Intercept_tr" << traitIds[t];
        output << std::setw(20) << name.str() << std::setw(16) << beta[t][0]
               << std::setw(16) << se[t][0] << std::setw(16) << seJk[t][0]
               << std::setw(16) << pval[t][0] << std::setw(16) << pvalJk[t][0] << std::endl;
    }
    for (int i = 1; i < termCount; i++) {
        for (int t = 0; t < 3; t++) {
            std::stringstream name;
            if (componentCount == 1) name << traitCodes[t] << "(G)/Vp_tr" << traitIds[t];
            else name << traitCodes[t] << "(G" << i << ")/Vp_tr" << traitIds[t];
            output << std::setw(20) << name.str() << std::setw(16) << beta[t][i]
                   << std::setw(16) << se[t][i] << std::setw(16) << seJk[t][i]
                   << std::setw(16) << pval[t][i] << std::setw(16) << pvalJk[t][i] << std::endl;
        }
    }
    if (componentCount > 1) {
        for (int t = 0; t < 3; t++) {
            std::stringstream name;
            name << "Sum of " << traitCodes[t] << "(G)/Vp_tr" << traitIds[t];
            output << std::setw(20) << name.str() << std::setw(16) << betaSum[t]
                   << std::setw(16) << seSum[t] << std::setw(16) << seSumJk[t]
                   << std::setw(16) << pvalSum[t] << std::setw(16) << pvalSumJk[t] << std::endl;
        }
    }
    for (int i = 0; i < componentCount; i++) {
        std::stringstream name;
        if (componentCount == 1) name << "rG";
        else name << "rG" << i + 1;
        output << std::setw(20) << name.str() << std::setw(16) << rG[i]
               << std::setw(16) << rGSe[i] << std::setw(16) << rGSeJk[i] << std::endl;
    }
    if (componentCount > 1) {
        output << std::setw(20) << "Total rG" << std::setw(16) << rGSum
               << std::setw(16) << rGSumSe << std::setw(16) << rGSumSeJk << std::endl;
    }
    output << std::setw(20) << "N_tr1" << std::setw(16) << n1 << std::endl;
    output << std::setw(20) << "N_tr2" << std::setw(16) << n2 << std::endl;
    output << std::endl;
    LOGGER << output.str() << std::endl;
    const std::string filename = input.outputPrefix + ".HEreg";
    std::ofstream file(filename.c_str());
    if (!file) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    file << output.str() << std::endl;
    LOGGER << "Results from Haseman-Elston regression have been saved in [" + filename + "]." << std::endl;
}

template HEBivariate::Layout<float> HEBivariate::alignPhenotypes<float>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int,
    const std::vector<std::string>&);
template HEBivariate::Layout<double> HEBivariate::alignPhenotypes<double>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int,
    const std::vector<std::string>&);
template void HEBivariate::run<float>(const Input<float>&);
template void HEBivariate::run<double>(const Input<double>&);
