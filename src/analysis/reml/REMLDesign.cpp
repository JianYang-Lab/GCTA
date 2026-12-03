#include "analysis/reml/REMLDesign.h"

#include "infra/Logger.h"

#include <algorithm>
#include <cstdlib>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

template <typename Scalar>
REMLDesign::Matrix<Scalar> REMLDesign::coefficientMatrix(
    const std::vector<std::string>& labels, const std::string& tooManyClasses,
    const std::string& singleClass) {
    std::vector<std::string> values(labels);
    std::stable_sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end()), values.end());
    if (values.size() > 0.5 * labels.size()) LOGGER.e(0, tooManyClasses);
    if (values.size() == 1) LOGGER.e(0, singleClass);

    const auto rowCount = static_cast<int>(labels.size());
    const auto columnCount = static_cast<int>(values.size());
    std::map<std::string, int> valueIndex;
    for (int i = 0; i < columnCount; i++) {
        valueIndex.insert(std::pair<std::string, int>(values[i], i));
    }

    Matrix<Scalar> coefficients(rowCount, columnCount);
    coefficients.setZero(rowCount, columnCount);
    for (int i = 0; i < rowCount; i++) {
        const std::map<std::string, int>::const_iterator iter =
            valueIndex.find(labels[i]);
        coefficients(i, iter->second) = static_cast<Scalar>(1.0);
    }
    return coefficients;
}

template <typename Scalar>
REMLDesign::Design<Scalar> REMLDesign::constructDesign(
    int sampleCount, const std::map<std::string, int>& idMap,
    bool hasQuantitativeCovariates, int quantitativeCovariateCount,
    const std::vector<std::string>& quantitativeCovariateIDs,
    const std::vector<std::vector<std::string>>& quantitativeCovariates,
    bool hasDiscreteCovariates, int discreteCovariateCount,
    const std::vector<std::string>& discreteCovariateIDs,
    const std::vector<std::vector<std::string>>& discreteCovariates,
    const std::vector<Matrix<Scalar>>& environmentFactors,
    const Matrix<Scalar>& quantitativeEnvironment) {
    int i = 0, j = 0;
    std::map<std::string, int>::const_iterator iter;

    Design<Scalar> design;
    design.columnCount = 1;
    Matrix<Scalar> quantitativeColumns;
    if (hasQuantitativeCovariates) {
        quantitativeColumns.resize(sampleCount, quantitativeCovariateCount);
        const int numQuantitativeCovariates = static_cast<int>(quantitativeCovariateIDs.size());
        for (i = 0; i < numQuantitativeCovariates; i++) {
            iter = idMap.find(quantitativeCovariateIDs[i]);
            if (iter == idMap.end()) continue;
            for (j = 0; j < quantitativeCovariateCount; j++) {
                quantitativeColumns(iter->second, j) = static_cast<Scalar>(
                    atof(quantitativeCovariates[i][j].c_str()));
            }
        }
        if (quantitativeCovariateCount == 0) {
            LOGGER.e(0, "no quantitative covariate is found.");
        }
        LOGGER << quantitativeCovariateCount
               << " quantitative variable(s) included as covariate(s)." << std::endl;
        design.columnCount += quantitativeCovariateCount;
    }

    std::vector<Matrix<Scalar>> discreteDummies;
    if (hasDiscreteCovariates) {
        std::vector<std::vector<std::string>> covariateValues(discreteCovariateCount);
        for (i = 0; i < discreteCovariateCount; i++) {
            covariateValues[i].resize(sampleCount);
        }
        const int numDiscreteCovariates = static_cast<int>(discreteCovariateIDs.size());
        for (i = 0; i < numDiscreteCovariates; i++) {
            iter = idMap.find(discreteCovariateIDs[i]);
            if (iter == idMap.end()) continue;
            for (j = 0; j < discreteCovariateCount; j++) {
                covariateValues[j][iter->second] = discreteCovariates[i][j];
            }
        }
        LOGGER << discreteCovariateCount
               << " discrete variable(s) included as covariate(s)." << std::endl;
        discreteDummies.resize(discreteCovariateCount);
        for (i = 0; i < discreteCovariateCount; i++) {
            std::stringstream error;
            error << "too many classes for the " << i + 1
                  << "th discrete variable. \nPlease use the --qcovar if it is a quantitative covariate.";
            const std::string tooManyClasses = error.str();
            error.str("");
            error << "the " << i + 1 << "th discrete variable has only one class.";
            const std::string singleClass = error.str();
            discreteDummies[i] = coefficientMatrix<Scalar>(
                covariateValues[i], tooManyClasses, singleClass);
            design.columnCount += static_cast<int>(discreteDummies[i].cols()) - 1;
        }
    }

    design.columnCount += static_cast<int>(quantitativeEnvironment.cols());
    const int numEnvironmentFactors = static_cast<int>(environmentFactors.size());
    for (i = 0; i < numEnvironmentFactors; i++) {
        design.columnCount +=
            static_cast<int>(environmentFactors[i].cols()) - 1;
    }

    int column = 0;
    design.matrix.resize(sampleCount, design.columnCount);
    design.matrix.block(0, column, sampleCount, 1) =
        Matrix<Scalar>::Ones(sampleCount, 1);
    column++;
    if (hasQuantitativeCovariates) {
        design.matrix.block(0, column, sampleCount,
                            quantitativeColumns.cols()) =
            quantitativeColumns;
        column += static_cast<int>(quantitativeColumns.cols());
    }
    const int numDiscreteDummies = static_cast<int>(discreteDummies.size());
    for (i = 0; i < numDiscreteDummies; i++) {
        const int dummyColumns = static_cast<int>(discreteDummies[i].cols()) - 1;
        design.matrix.block(0, column, sampleCount, dummyColumns) =
            discreteDummies[i].block(0, 1, sampleCount, dummyColumns);
        column += dummyColumns;
    }
    if (quantitativeEnvironment.cols() > 0) {
        design.matrix.block(0, column, sampleCount,
                            quantitativeEnvironment.cols()) =
            quantitativeEnvironment;
        column += static_cast<int>(quantitativeEnvironment.cols());
    }
    for (i = 0; i < numEnvironmentFactors; i++) {
        const int dummyColumns = static_cast<int>(environmentFactors[i].cols()) - 1;
        design.matrix.block(0, column, sampleCount, dummyColumns) =
            environmentFactors[i].block(0, 1, sampleCount, dummyColumns);
        column += dummyColumns;
    }
    return design;
}

template REMLDesign::Matrix<float> REMLDesign::coefficientMatrix<float>(
    const std::vector<std::string>&, const std::string&, const std::string&);
template REMLDesign::Matrix<double> REMLDesign::coefficientMatrix<double>(
    const std::vector<std::string>&, const std::string&, const std::string&);

template REMLDesign::Design<float> REMLDesign::constructDesign<float>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::vector<Matrix<float>>&, const Matrix<float>&);
template REMLDesign::Design<double> REMLDesign::constructDesign<double>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::vector<Matrix<double>>&, const Matrix<double>&);
