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
reml_design::Matrix<Scalar> reml_design::coefficient_matrix(
    const std::vector<std::string>& labels, const std::string& too_many_classes,
    const std::string& single_class) {
    std::vector<std::string> values(labels);
    std::stable_sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end()), values.end());
    if (values.size() > 0.5 * labels.size()) LOGGER.e(0, too_many_classes);
    if (values.size() == 1) LOGGER.e(0, single_class);

    const auto row_count = static_cast<int>(labels.size());
    const auto column_count = static_cast<int>(values.size());
    std::map<std::string, int> value_index;
    for (int i = 0; i < column_count; i++) {
        value_index.insert(std::pair<std::string, int>(values[i], i));
    }

    Matrix<Scalar> coefficients(row_count, column_count);
    coefficients.setZero(row_count, column_count);
    for (int i = 0; i < row_count; i++) {
        const std::map<std::string, int>::const_iterator iter =
            value_index.find(labels[i]);
        coefficients(i, iter->second) = static_cast<Scalar>(1.0);
    }
    return coefficients;
}

template <typename Scalar>
reml_design::Design<Scalar> reml_design::construct_design(
    int sample_count, const std::map<std::string, int>& id_map,
    bool has_quantitative_covariates, int quantitative_covariate_count,
    const std::vector<std::string>& quantitative_covariate_ids,
    const std::vector<std::vector<std::string>>& quantitative_covariates,
    bool has_discrete_covariates, int discrete_covariate_count,
    const std::vector<std::string>& discrete_covariate_ids,
    const std::vector<std::vector<std::string>>& discrete_covariates,
    const std::vector<Matrix<Scalar>>& environment_factors,
    const Matrix<Scalar>& quantitative_environment) {
    int i = 0, j = 0;
    std::map<std::string, int>::const_iterator iter;

    Design<Scalar> design;
    design.column_count_ = 1;
    Matrix<Scalar> quantitative_columns;
    if (has_quantitative_covariates) {
        quantitative_columns.resize(sample_count, quantitative_covariate_count);
        const int num_quantitative_covariates = static_cast<int>(quantitative_covariate_ids.size());
        for (i = 0; i < num_quantitative_covariates; i++) {
            iter = id_map.find(quantitative_covariate_ids[i]);
            if (iter == id_map.end()) continue;
            for (j = 0; j < quantitative_covariate_count; j++) {
                quantitative_columns(iter->second, j) = static_cast<Scalar>(
                    atof(quantitative_covariates[i][j].c_str()));
            }
        }
        if (quantitative_covariate_count == 0) {
            LOGGER.e(0, "no quantitative covariate is found.");
        }
        LOGGER << quantitative_covariate_count
               << " quantitative variable(s) included as covariate(s)." << std::endl;
        design.column_count_ += quantitative_covariate_count;
    }

    std::vector<Matrix<Scalar>> discrete_dummies;
    if (has_discrete_covariates) {
        std::vector<std::vector<std::string>> covariate_values(discrete_covariate_count);
        for (i = 0; i < discrete_covariate_count; i++) {
            covariate_values[i].resize(sample_count);
        }
        const int num_discrete_covariates = static_cast<int>(discrete_covariate_ids.size());
        for (i = 0; i < num_discrete_covariates; i++) {
            iter = id_map.find(discrete_covariate_ids[i]);
            if (iter == id_map.end()) continue;
            for (j = 0; j < discrete_covariate_count; j++) {
                covariate_values[j][iter->second] = discrete_covariates[i][j];
            }
        }
        LOGGER << discrete_covariate_count
               << " discrete variable(s) included as covariate(s)." << std::endl;
        discrete_dummies.resize(discrete_covariate_count);
        for (i = 0; i < discrete_covariate_count; i++) {
            std::stringstream error;
            error << "too many classes for the " << i + 1
                  << "th discrete variable. \nPlease use the --qcovar if it is a quantitative covariate.";
            const std::string too_many_classes = error.str();
            error.str("");
            error << "the " << i + 1 << "th discrete variable has only one class.";
            const std::string single_class = error.str();
            discrete_dummies[i] = coefficient_matrix<Scalar>(
                covariate_values[i], too_many_classes, single_class);
            design.column_count_ += static_cast<int>(discrete_dummies[i].cols()) - 1;
        }
    }

    design.column_count_ += static_cast<int>(quantitative_environment.cols());
    const int num_environment_factors = static_cast<int>(environment_factors.size());
    for (i = 0; i < num_environment_factors; i++) {
        design.column_count_ +=
            static_cast<int>(environment_factors[i].cols()) - 1;
    }

    int column = 0;
    design.matrix_.resize(sample_count, design.column_count_);
    design.matrix_.block(0, column, sample_count, 1) =
        Matrix<Scalar>::Ones(sample_count, 1);
    column++;
    if (has_quantitative_covariates) {
        design.matrix_.block(0, column, sample_count,
                             quantitative_columns.cols()) =
            quantitative_columns;
        column += static_cast<int>(quantitative_columns.cols());
    }
    const int num_discrete_dummies = static_cast<int>(discrete_dummies.size());
    for (i = 0; i < num_discrete_dummies; i++) {
        const int dummy_columns = static_cast<int>(discrete_dummies[i].cols()) - 1;
        design.matrix_.block(0, column, sample_count, dummy_columns) =
            discrete_dummies[i].block(0, 1, sample_count, dummy_columns);
        column += dummy_columns;
    }
    if (quantitative_environment.cols() > 0) {
        design.matrix_.block(0, column, sample_count,
                             quantitative_environment.cols()) =
            quantitative_environment;
        column += static_cast<int>(quantitative_environment.cols());
    }
    for (i = 0; i < num_environment_factors; i++) {
        const int dummy_columns = static_cast<int>(environment_factors[i].cols()) - 1;
        design.matrix_.block(0, column, sample_count, dummy_columns) =
            environment_factors[i].block(0, 1, sample_count, dummy_columns);
        column += dummy_columns;
    }
    return design;
}

template reml_design::Matrix<float> reml_design::coefficient_matrix<float>(
    const std::vector<std::string>&, const std::string&, const std::string&);
template reml_design::Matrix<double> reml_design::coefficient_matrix<double>(
    const std::vector<std::string>&, const std::string&, const std::string&);

template reml_design::Design<float> reml_design::construct_design<float>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::vector<Matrix<float>>&, const Matrix<float>&);
template reml_design::Design<double> reml_design::construct_design<double>(
    int, const std::map<std::string, int>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, bool, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::vector<Matrix<double>>&, const Matrix<double>&);
