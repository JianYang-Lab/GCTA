#include "analysis/reml/REMLEnvironment.h"

#include "analysis/reml/REMLDesign.h"

#include <cstdlib>
#include <map>
#include <sstream>
#include <string>
#include <vector>

template <typename Scalar>
REMLEnvironment::Factors<Scalar> REMLEnvironment::alignFactors(
    int sampleCount, const std::map<std::string, int>& idRows,
    bool hasQuantitative, int quantitativeCount,
    const std::vector<std::string>& quantitativeIds,
    const std::vector<std::vector<std::string>>& quantitativeValues,
    bool hasCategorical, int categoricalCount,
    const std::vector<std::string>& categoricalIds,
    const std::vector<std::vector<std::string>>& categoricalValues) {
    Factors<Scalar> factors;
    if (hasQuantitative) {
        factors.quantitative.resize(sampleCount, quantitativeCount);
        const int numQuantitativeFactors = static_cast<int>(quantitativeIds.size());
        for (int i = 0; i < numQuantitativeFactors; i++) {
            const std::map<std::string, int>::const_iterator iter =
                idRows.find(quantitativeIds[i]);
            if (iter == idRows.end()) continue;
            for (int j = 0; j < quantitativeCount; j++) {
                factors.quantitative(iter->second, j) = static_cast<Scalar>(
                    atof(quantitativeValues[i][j].c_str()));
            }
        }
    }

    if (hasCategorical) {
        std::vector<std::vector<std::string>> levels(categoricalCount);
        for (int i = 0; i < categoricalCount; i++) {
            levels[i].resize(sampleCount);
        }
        const int numCategoricalFactors = static_cast<int>(categoricalIds.size());
        for (int i = 0; i < numCategoricalFactors; i++) {
            const std::map<std::string, int>::const_iterator iter =
                idRows.find(categoricalIds[i]);
            if (iter == idRows.end()) continue;
            for (int j = 0; j < categoricalCount; j++) {
                levels[j][iter->second] = categoricalValues[i][j];
            }
        }
        factors.categorical.resize(categoricalCount);
        for (int j = 0; j < categoricalCount; j++) {
            std::stringstream error;
            error << "too many classes for the " << j + 1
                  << "th environmental factor. \nPlease make sure you input a discrete variable as the environmental factor.";
            const std::string tooManyClasses = error.str();
            error.str("");
            error << "the " << j + 1
                  << "th environmental factor has only one class.";
            const std::string singleClass = error.str();
            factors.categorical[j] = REMLDesign::coefficientMatrix<Scalar>(
                levels[j], tooManyClasses, singleClass);
        }
    }
    return factors;
}

std::vector<int> REMLEnvironment::componentIndices(
    int grmCount, int quantitativeEnvironmentCount,
    int categoricalEnvironmentCount) {
    const int componentCount = grmCount * (1 + quantitativeEnvironmentCount + categoricalEnvironmentCount);
    std::vector<int> indices;
    indices.reserve(componentCount + 1);
    for (int i = 0; i <= componentCount; i++) indices.push_back(i);
    return indices;
}

template <typename Scalar>
void REMLEnvironment::appendInteractions(
    std::vector<REMLEnvironment::Matrix<Scalar>>& components, int grmCount,
    const REMLEnvironment::Factors<Scalar>& factors) {
    int pos = grmCount;
    const auto sampleCount = static_cast<int>(factors.quantitative.rows());
    const int numQuantitativeColumns = static_cast<int>(factors.quantitative.cols());
    for (int j = 0; j < numQuantitativeColumns; j++) {
        const Matrix<Scalar> interaction =
            factors.quantitative.block(0, j, sampleCount, 1) * factors.quantitative.block(0, j, sampleCount, 1).transpose();
        for (int i = 0; i < grmCount; i++, pos++) {
            components[pos] = components[i].array() * interaction.array();
        }
    }
    const int numCategorical = static_cast<int>(factors.categorical.size());
    for (int j = 0; j < numCategorical; j++) {
        const Matrix<Scalar> interaction =
            factors.categorical[j] * factors.categorical[j].transpose();
        for (int i = 0; i < grmCount; i++, pos++) {
            components[pos] = components[i].array() * interaction.array();
        }
    }
}

template REMLEnvironment::Factors<float> REMLEnvironment::alignFactors<float>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&);
template REMLEnvironment::Factors<double> REMLEnvironment::alignFactors<double>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&);

template void REMLEnvironment::appendInteractions<float>(
    std::vector<Matrix<float>>&, int, const Factors<float>&);
template void REMLEnvironment::appendInteractions<double>(
    std::vector<Matrix<double>>&, int, const Factors<double>&);
