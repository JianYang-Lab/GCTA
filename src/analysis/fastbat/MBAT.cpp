#include "infra/numeric_backend.h"

#include "analysis/fastbat/MBAT.h"

#include "analysis/stat/Distributions.h"
#include "analysis/fastbat/SBAT.h"

#include "infra/Logger.h"

#include <Eigen/Eigenvalues>

#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#if defined _WIN32 || defined _WIN64
#include <corecrt_math_defines.h>
#endif

void MBAT::writeSetHeader(std::ostream& out, bool printAll) {
    out << "Set\tNo.SNPs\tTopSNP\tTopSNP_Pvalue\tNo.Eigenvalues\tChisq_mBAT\tP_mBATcombo";
    if (printAll) out << "\tP_mBAT\tChisq_fastBAT\tP_fastBAT";
    out << std::endl;
}

void MBAT::writeSetRow(std::ostream& out, const SetOutputRecord& record, bool printAll) {
    out << record.name << "\t" << record.count << "\t" << record.topName << "\t" << record.topPvalue << "\t"
        << record.eigenvalueCount << "\t" << record.mbatChisq << "\t" << record.combinedPvalue;
    if (printAll) out << "\t" << record.mbatPvalue << "\t" << record.fastbatChisq << "\t" << record.fastbatPvalue;
    out << std::endl;
}

void MBAT::writeGeneHeader(std::ostream& out, bool printAll) {
    out << "Gene\tChr\tStart\tEnd\tNo.SNPs\tSNP_start\tSNP_end\tTopSNP\tTopSNP_Pvalue\tNo.Eigenvalues\tChisq_mBAT\tP_mBATcombo";
    if (printAll) out << "\tP_mBAT\tChisq_fastBAT\tP_fastBAT";
    out << std::endl;
}

void MBAT::writeGeneRow(std::ostream& out, const GeneOutputRecord& record, bool printAll) {
    out << record.name << "\t" << record.chromosome << "\t" << record.start << "\t" << record.end << "\t"
        << record.count << "\t" << record.snpStart << "\t" << record.snpEnd << "\t" << record.topName << "\t"
        << record.topPvalue << "\t" << record.eigenvalueCount << "\t" << record.mbatChisq << "\t"
        << record.combinedPvalue;
    if (printAll) out << "\t" << record.mbatPvalue << "\t" << record.fastbatChisq << "\t" << record.fastbatPvalue;
    out << std::endl;
}

double MBAT::combinedPvalue(double mbatPvalue, double fastbatPvalue) {
    double values[2] = {mbatPvalue, fastbatPvalue};
    int small[2] = {0, 0};
    for (int k = 0; k < 2; k++) {
        if (values[k] == 1.0) values[k] = 1.0 - 1e-16;
        if (values[k] < 1e-16) small[k] = 1;
    }

    double statistic = 0.0;
    const int smallCount = small[0] + small[1];
    if (smallCount == 0) {
        for (int k = 0; k < 2; k++) statistic += std::tan((0.5 - values[k]) * M_PI);
    } else if (smallCount == 1) {
        for (int k = 0; k < 2; k++) {
            if (small[k] == 0) {
                statistic = 1.0 / values[1 - k] / M_PI + std::tan((0.5 - values[k]) * M_PI);
            } else {
                statistic = 1.0 / values[k] / M_PI + std::tan((0.5 - values[1 - k]) * M_PI);
            }
        }
    } else {
        for (int k = 0; k < 2; k++) statistic += 1.0 / values[k] / M_PI;
    }
    statistic /= 2.0;

    if (statistic > 1e15) return 1.0 / statistic / M_PI;
    return 0.5 - std::atan(statistic) / M_PI;
}

void MBAT::svdDecomposition(Eigen::MatrixXf& matrix, double proportion, int& eigenvalueCount,
                            Eigen::VectorXd& eigenvaluesUsed, Eigen::MatrixXd& vectorsUsed) {
    Eigen::VectorXd cumulative;
    double sum = 0.0;
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solver(matrix);
    const Eigen::VectorXd eigenvalues = solver.eigenvalues().cast<double>();
    const Eigen::MatrixXd eigenvectors = solver.eigenvectors().cast<double>();
    int reverse = eigenvalues.size();
    cumulative.resize(reverse);
    const int numEigenvalues = static_cast<int>(eigenvalues.size());
    cumulative.setZero();
    reverse--;
    if (eigenvalues(reverse) < 0) LOGGER.e(0, "all eigenvector are negative");
    cumulative(reverse) = eigenvalues(reverse);
    sum = eigenvalues(reverse);
    reverse--;

    while (eigenvalues(reverse) > 1e-10) {
        sum += eigenvalues(reverse);
        cumulative(reverse) = eigenvalues(reverse) + cumulative(reverse + 1);
        reverse--;
        if (reverse < 0) break;
    }
    cumulative *= 1.0 / sum;
    bool haveValue = false;
    for (reverse = reverse + 1; reverse < numEigenvalues; reverse++) {
        if (proportion >= cumulative(reverse)) {
            reverse--;
            haveValue = true;
            break;
        }
    }
    if (!haveValue) reverse = eigenvalues.size() - 1;

    vectorsUsed = eigenvectors.rightCols(eigenvalues.size() - reverse);
    eigenvaluesUsed = eigenvalues.tail(eigenvalues.size() - reverse);
    eigenvalueCount = eigenvalues.size() - reverse;
}

MBAT::AssociationResult MBAT::association(Eigen::MatrixXf& correlation, double proportion,
                                          const Eigen::VectorXd& zscores) {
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

MBAT::SetResult MBAT::evaluateSet(const std::vector<int>& indices, const std::vector<std::string>& snpNames,
                                  const std::vector<double>& snpPvalues, const std::vector<double>& beta,
                                  const std::vector<double>& betaSe, const std::vector<double>& snpChisq,
                                  double gamma, double cutoff,
                                  const std::function<SBAT::Result(const std::vector<int>&)>& lambdaCalculator) {
    SetResult result;
    result.count = indices.size();
    result.fastbatChisq = 0.0;
    result.topPvalue = 2.0;
    result.topName = "na";
    result.multiSNP = false;
    for (int index : indices) {
        if (result.topPvalue > snpPvalues[index]) {
            result.topPvalue = snpPvalues[index];
            result.topName = snpNames[index];
        }
        result.fastbatChisq += snpChisq[index];
    }

    if (result.count == 1) {
        result.fastbatPvalue = Distributions::chiSquareUpperSentinel(result.fastbatChisq, 1.0);
        const AssociationResult association = singletonAssociation(beta[indices[0]] / betaSe[indices[0]]);
        result.eigenvalueCount = association.eigenvalueCount;
        result.mbatChisq = association.chisq;
        result.mbatPvalue = association.pvalue;
    } else {
        result.multiSNP = true;
        SBAT::Result lambda = lambdaCalculator(indices);
        Eigen::VectorXd zscores(indices.size());
        for (std::size_t k = 0; k < indices.size(); k++) {
            zscores[k] = beta[indices[k]] / betaSe[indices[k]];
        }
        const AssociationResult associationResult = association(lambda.correlation, gamma, zscores);
        result.eigenvalueCount = associationResult.eigenvalueCount;
        result.mbatChisq = associationResult.chisq;
        result.mbatPvalue = associationResult.pvalue;

        std::vector<double> chisq;
        for (int index : indices) chisq.push_back(snpChisq[index]);
        const SBAT::FastBATResult fastbat = SBAT::evaluateFastBAT(chisq, result.fastbatChisq, cutoff, lambda);
        result.fastbatChisq = fastbat.chisq;
        result.count = lambda.count;
        result.fastbatPvalue = fastbat.pvalue;
        result.subset = lambda.subset;
    }
    result.combinedPvalue = combinedPvalue(result.mbatPvalue, result.fastbatPvalue);
    return result;
}
