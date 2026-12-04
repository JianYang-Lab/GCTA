#include "analysis/reml/REMLEnvironment.h"

#include "analysis/reml/REMLDesign.h"

#include <cstdlib>
#include <map>
#include <sstream>
#include <string>
#include <vector>

template <typename Scalar>
reml_environment::Factors<Scalar> reml_environment::align_factors(
    int sample_count, const std::map<std::string, int>& id_rows,
    bool has_quantitative, int quantitative_count,
    const std::vector<std::string>& quantitative_ids,
    const std::vector<std::vector<std::string>>& quantitative_values,
    bool has_categorical, int categorical_count,
    const std::vector<std::string>& categorical_ids,
    const std::vector<std::vector<std::string>>& categorical_values) {
    Factors<Scalar> factors;
    if (has_quantitative) {
        factors.quantitative_.resize(sample_count, quantitative_count);
        const int num_quantitative_factors = static_cast<int>(quantitative_ids.size());
        for (int i = 0; i < num_quantitative_factors; i++) {
            const std::map<std::string, int>::const_iterator iter =
                id_rows.find(quantitative_ids[i]);
            if (iter == id_rows.end()) continue;
            for (int j = 0; j < quantitative_count; j++) {
                factors.quantitative_(iter->second, j) = static_cast<Scalar>(
                    atof(quantitative_values[i][j].c_str()));
            }
        }
    }

    if (has_categorical) {
        std::vector<std::vector<std::string>> levels(categorical_count);
        for (int i = 0; i < categorical_count; i++) {
            levels[i].resize(sample_count);
        }
        const int num_categorical_factors = static_cast<int>(categorical_ids.size());
        for (int i = 0; i < num_categorical_factors; i++) {
            const std::map<std::string, int>::const_iterator iter =
                id_rows.find(categorical_ids[i]);
            if (iter == id_rows.end()) continue;
            for (int j = 0; j < categorical_count; j++) {
                levels[j][iter->second] = categorical_values[i][j];
            }
        }
        factors.categorical_.resize(categorical_count);
        for (int j = 0; j < categorical_count; j++) {
            std::stringstream error;
            error << "too many classes for the " << j + 1
                  << "th environmental factor. \nPlease make sure you input a discrete variable as the environmental factor.";
            const std::string too_many_classes = error.str();
            error.str("");
            error << "the " << j + 1
                  << "th environmental factor has only one class.";
            const std::string single_class = error.str();
            factors.categorical_[j] = reml_design::coefficient_matrix<Scalar>(
                levels[j], too_many_classes, single_class);
        }
    }
    return factors;
}

std::vector<int> reml_environment::component_indices(
    int grm_count, int quantitative_environment_count,
    int categorical_environment_count) {
    const int component_count = grm_count * (1 + quantitative_environment_count + categorical_environment_count);
    std::vector<int> indices;
    indices.reserve(component_count + 1);
    for (int i = 0; i <= component_count; i++) indices.push_back(i);
    return indices;
}

template <typename Scalar>
void reml_environment::append_interactions(
    std::vector<reml_environment::Matrix<Scalar>>& components, int grm_count,
    const reml_environment::Factors<Scalar>& factors) {
    int pos = grm_count;
    const auto sample_count = static_cast<int>(factors.quantitative_.rows());
    const int num_quantitative_columns = static_cast<int>(factors.quantitative_.cols());
    for (int j = 0; j < num_quantitative_columns; j++) {
        const Matrix<Scalar> interaction =
            factors.quantitative_.block(0, j, sample_count, 1) * factors.quantitative_.block(0, j, sample_count, 1).transpose();
        for (int i = 0; i < grm_count; i++, pos++) {
            components[pos] = components[i].array() * interaction.array();
        }
    }
    const int num_categorical = static_cast<int>(factors.categorical_.size());
    for (int j = 0; j < num_categorical; j++) {
        const Matrix<Scalar> interaction =
            factors.categorical_[j] * factors.categorical_[j].transpose();
        for (int i = 0; i < grm_count; i++, pos++) {
            components[pos] = components[i].array() * interaction.array();
        }
    }
}

template reml_environment::Factors<float> reml_environment::align_factors<float>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&);
template reml_environment::Factors<double> reml_environment::align_factors<double>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&);

template void reml_environment::append_interactions<float>(
    std::vector<Matrix<float>>&, int, const Factors<float>&);
template void reml_environment::append_interactions<double>(
    std::vector<Matrix<double>>&, int, const Factors<double>&);
