#include "infra/cpu.h"

#include "analysis/MBAT.h"

#include "analysis/Distributions.h"

#include <Eigen/Eigenvalues>

#include <cmath>
#include <iostream>

#if defined _WIN32 || defined _WIN64
#include <corecrt_math_defines.h>
#endif

double MBAT::combinedPvalue(double mbatPvalue, double fastbatPvalue) {
    double values[2] = {mbatPvalue, fastbatPvalue};
    int small[2] = {0, 0};
    for(int k = 0; k < 2; k++) {
        if(values[k] == 1.0) values[k] = 1.0 - 1e-16;
        if(values[k] < 1e-16) small[k] = 1;
    }

    double statistic = 0.0;
    const int smallCount = small[0] + small[1];
    if(smallCount == 0) {
        for(int k = 0; k < 2; k++) statistic += std::tan((0.5 - values[k]) * M_PI);
    } else if(smallCount == 1) {
        for(int k = 0; k < 2; k++) {
            if(small[k] == 0) {
                statistic = 1.0 / values[1 - k] / M_PI + std::tan((0.5 - values[k]) * M_PI);
            } else {
                statistic = 1.0 / values[k] / M_PI + std::tan((0.5 - values[1 - k]) * M_PI);
            }
        }
    } else {
        for(int k = 0; k < 2; k++) statistic += 1.0 / values[k] / M_PI;
    }
    statistic /= 2.0;

    if(statistic > 1e15) return 1.0 / statistic / M_PI;
    return 0.5 - std::atan(statistic) / M_PI;
}

void MBAT::svdDecomposition(Eigen::MatrixXf &matrix, double proportion, int &eigenvalueCount,
                            Eigen::VectorXd &eigenvaluesUsed, Eigen::MatrixXd &vectorsUsed) {
    Eigen::VectorXd cumulative;
    double sum = 0.0;
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solver(matrix);
    const Eigen::VectorXd eigenvalues = solver.eigenvalues().cast<double>();
    const Eigen::MatrixXd eigenvectors = solver.eigenvectors().cast<double>();
    int reverse = eigenvalues.size();
    cumulative.resize(reverse);
    cumulative.setZero();
    reverse--;
    if(eigenvalues(reverse) < 0) std::cout << "Error, all eigenvector are negative" << std::endl;
    cumulative(reverse) = eigenvalues(reverse);
    sum = eigenvalues(reverse);
    reverse--;

    while(eigenvalues(reverse) > 1e-10) {
        sum += eigenvalues(reverse);
        cumulative(reverse) = eigenvalues(reverse) + cumulative(reverse + 1);
        reverse--;
        if(reverse < 0) break;
    }
    cumulative *= 1.0 / sum;
    bool haveValue = false;
    for(reverse = reverse + 1; reverse < eigenvalues.size(); reverse++) {
        if(proportion >= cumulative(reverse)) {
            reverse--;
            haveValue = true;
            break;
        }
    }
    if(!haveValue) reverse = eigenvalues.size() - 1;

    vectorsUsed = eigenvectors.rightCols(eigenvalues.size() - reverse);
    eigenvaluesUsed = eigenvalues.tail(eigenvalues.size() - reverse);
    eigenvalueCount = eigenvalues.size() - reverse;
}

MBAT::AssociationResult MBAT::association(Eigen::MatrixXf &correlation, double proportion,
                                           const Eigen::VectorXd &zscores) {
    AssociationResult result;
    Eigen::VectorXd eigenvalues;
    Eigen::MatrixXd vectors;
    svdDecomposition(correlation, proportion, result.eigenvalueCount, eigenvalues, vectors);
    const Eigen::MatrixXd projected = vectors.transpose() * zscores;
    const Eigen::MatrixXd inverse = eigenvalues.asDiagonal().inverse();
    result.chisq = (projected.transpose() * inverse * projected)(0);
    result.pvalue = Distributions::chiSquareUpperSentinel(result.chisq, result.eigenvalueCount);
    return result;
}

MBAT::AssociationResult MBAT::singletonAssociation(double zscore) {
    AssociationResult result;
    result.eigenvalueCount = 1;
    const float projected = 1.0f * static_cast<float>(zscore);
    const float inverse = 1.0f / 0.9999997f;
    result.chisq = projected * inverse * projected;
    result.pvalue = Distributions::chiSquareUpperSentinel(result.chisq, result.eigenvalueCount);
    return result;
}
