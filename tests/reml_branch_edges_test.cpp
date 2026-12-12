#include "analysis/reml/REMLBending.h"
#include "analysis/reml/REMLConstraints.h"
#include "analysis/reml/REMLDesign.h"
#include "analysis/reml/REMLInformation.h"
#include "analysis/reml/REMLInitialization.h"
#include "analysis/reml/REMLPrediction.h"
#include "analysis/reml/REMLResidual.h"
#include "analysis/reml/REMLSampleLayout.h"
#include "analysis/reml/WithinFamilyREML.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#ifndef _WIN32
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool expect_close(double actual, double expected, double tolerance,
                  const std::string& label) {
    if (std::fabs(actual - expected) <= tolerance * std::max(1.0, std::fabs(expected))) {
        return true;
    }
    std::cerr << label << ": " << actual << " != " << expected << std::endl;
    return false;
}

long long process_id() {
#ifdef _WIN32
    return 0;
#else
    return static_cast<long long>(::getpid());
#endif
}

std::filesystem::path temp_directory() {
    const std::filesystem::path directory =
        std::filesystem::temp_directory_path() /
        ("gcta_reml_branch_edges_" + std::to_string(process_id()));
    std::filesystem::create_directories(directory);
    return directory;
}

bool test_empty_sample_layout() {
    const std::vector<std::string> no_families;
    const std::vector<std::string> no_individuals;
    const std::vector<int> no_keep;
    const std::vector<std::string> no_phenotype_ids;
    const std::vector<std::vector<std::string>> no_phenotype_values;

    const reml_sample_layout::SampleMap samples =
        reml_sample_layout::make_sample_map(no_families, no_individuals, no_keep);
    if (!check(samples.ids_.empty() && samples.id_rows_.empty(),
               "empty keep did not produce an empty sample map")) return false;

    const auto phenotype = reml_sample_layout::fill_phenotype<double>(
        samples.id_rows_, 0, no_phenotype_ids, no_phenotype_values, 1);
    if (!check(phenotype.size() == 0, "empty fillPhenotype did not stay empty")) return false;

    std::map<std::string, int> rows;
    rows.insert(std::pair<std::string, int>("F1:I0", 0));
    const auto zero_phenotype = reml_sample_layout::fill_phenotype<double>(
        rows, 1, no_phenotype_ids, no_phenotype_values, 1);
    if (!check(zero_phenotype.size() == 1 && zero_phenotype[0] == 0.0,
               "fillPhenotype without records did not zero the row")) return false;

    const auto layout = reml_sample_layout::align_phenotype<double>(
        no_families, no_individuals, no_keep, no_phenotype_ids, no_phenotype_values, 1);
    if (!check(layout.ids_.empty() && layout.id_rows_.empty() &&
                   layout.phenotype_.size() == 0,
               "empty alignPhenotype did not stay empty")) return false;

    return true;
}

bool test_empty_prediction(const std::filesystem::path& directory) {
    const std::vector<reml_prediction::Matrix<double>> dense_components;
    const reml_prediction::Components<double> sparse_components;
    const std::vector<int> no_indices;
    const Eigen::VectorXd no_variance(0);
    const Eigen::VectorXd py = (Eigen::VectorXd(2) << 0.5, -0.5).finished();

    const auto dense = reml_prediction::random_effects<double>(
        dense_components, no_indices, py, no_variance);
    if (!check(dense.rows() == 2 && dense.cols() == 0,
               "dense randomEffects with no components did not produce an empty block")) {
        return false;
    }
    const auto sparse = reml_prediction::random_effects<double>(
        sparse_components, no_indices, py, no_variance);
    if (!check(sparse.rows() == 2 && sparse.cols() == 0,
               "sparse randomEffects with no components did not produce an empty block")) {
        return false;
    }

    const Eigen::MatrixXd inverse_v = Eigen::MatrixXd::Identity(2, 2);
    const Eigen::MatrixXd inverse_vx = Eigen::MatrixXd::Zero(2, 1);
    const Eigen::MatrixXd inverse_xt_vx = Eigen::MatrixXd::Identity(1, 1);
    const Eigen::MatrixXd covariates = Eigen::MatrixXd::Ones(2, 1);
    const auto cross_validated = reml_prediction::cross_validated_blup<double>(
        dense_components, no_indices, inverse_v, inverse_vx, inverse_xt_vx,
        covariates, py, no_variance);
    if (!check(cross_validated.fixed_effects_.size() == 1 &&
                   cross_validated.b_blups_.rows() == 2 &&
                   cross_validated.b_blups_.cols() == 0 &&
                   cross_validated.cv_blups_.cols() == 0,
               "crossValidatedBLUP with no components kept columns")) {
        return false;
    }

    const std::vector<std::string> fids{"F1", "F1"};
    const std::vector<std::string> pids{"I0", "I1"};
    const std::vector<int> no_keep;
    const std::string individual_file = (directory / "empty.indi.blp").string();
    reml_prediction::write_individual_effects<double>(
        individual_file, fids, pids, no_keep, py, no_variance, Eigen::MatrixXd(0, 0));
    if (!check(std::filesystem::exists(individual_file) &&
                   std::filesystem::file_size(individual_file) == 0,
               "writeIndividualEffects with no kept samples wrote output")) {
        return false;
    }

    const std::string cv_file = (directory / "empty.indi.cvblp").string();
    std::ofstream output(cv_file.c_str());
    if (!check(static_cast<bool>(output), "could not open the cvBLUP scratch file")) return false;
    reml_prediction::write_cross_validated_effects<double>(
        output, cv_file, fids, pids, no_keep, Eigen::MatrixXd(0, 0),
        Eigen::MatrixXd(0, 0));
    output.close();
    return check(std::filesystem::file_size(cv_file) == 0,
                 "writeCrossValidatedEffects with no kept samples wrote output");
}

bool test_empty_information() {
    const Eigen::MatrixXd projection = Eigen::MatrixXd::Identity(3, 3);
    const std::vector<reml_information::Matrix<double>> dense_components;
    const reml_information::Components<double> sparse_components;
    const std::vector<int> no_indices;

    reml_information::Vector<double> dense_traces;
    reml_information::trace_products<double>(projection, dense_components, no_indices,
                                             dense_traces);
    reml_information::Vector<double> sparse_traces;
    reml_information::trace_products<double>(projection, sparse_components, no_indices,
                                             sparse_traces);
    if (!check(dense_traces.size() == 0 && sparse_traces.size() == 0,
               "traceProducts with no components produced entries")) return false;

    reml_information::Matrix<double> dense_information;
    reml_information::fisher_information<double>(
        projection, dense_components, no_indices, dense_information);
    reml_information::Matrix<double> sparse_information;
    reml_information::fisher_information<double>(
        projection, sparse_components, no_indices, sparse_information);
    return check(dense_information.rows() == 0 && dense_information.cols() == 0 &&
                     sparse_information.rows() == 0 && sparse_information.cols() == 0,
                 "fisherInformation with no components produced a matrix");
}

bool test_empty_constraints_and_residual() {
    reml_constraints::Vector<double> empty;
    if (!check(reml_constraints::constrain_univariate(empty, 1.0) == 0,
               "constrainUnivariate on an empty vector counted constraints")) {
        return false;
    }
    const std::vector<int> no_positions;
    if (!check(reml_constraints::constrain_bivariate(empty, no_positions, no_positions, 1.0) == 0,
               "constrainBivariate on empty vectors counted constraints")) {
        return false;
    }

    Eigen::MatrixXd residual(0, 0);
    const std::map<std::string, int> no_rows;
    const std::vector<std::string> no_weights;
    const std::vector<double> no_values;
    reml_residual::apply_weights(residual, no_rows, no_weights, no_values);
    return check(residual.size() == 0, "applyWeights on an empty residual changed it");
}

bool test_single_component_bending_and_family() {
    std::vector<Eigen::MatrixXd> components{Eigen::MatrixXd::Identity(3, 3)};
    const std::vector<int> indices{0};
    Eigen::MatrixXd inverse_v;
    Eigen::MatrixXd projection;
    reml_bending::bend_components(components, indices, 0.01, inverse_v, projection);
    if (!check(inverse_v.size() == 0 && projection.size() == 0,
               "single-component bendComponents changed its unwritten outputs")) {
        return false;
    }
    if (!check(components[0].isApprox(Eigen::MatrixXd::Identity(3, 3)),
               "single-component bendComponents modified the only component")) {
        return false;
    }

    const std::vector<Eigen::MatrixXd> dense{Eigen::MatrixXd::Identity(3, 3)};
    within_family_reml::Components<double> sparse;
    within_family_reml::sparsify<double>(dense, sparse, indices, 3);
    if (!check(sparse.size() == 1 && sparse[0].rows() == 3,
               "single-component sparsify produced the wrong size")) return false;

    Eigen::MatrixXd inverse;
    double logdet = 0.0;
    const Eigen::VectorXd variance = (Eigen::VectorXd(1) << 2.0).finished();
    if (!check(within_family_reml::invert<double>(indices, sparse, 3, variance,
                                                  inverse, logdet),
               "single-component within-family inversion failed")) {
        return false;
    }
    if (!check(std::fabs(inverse(0, 0) - 0.5) < 1e-12 &&
                   std::fabs(inverse(1, 2)) < 1e-12,
               "single-component within-family inverse differs")) return false;
    return expect_close(logdet, 3.0 * std::log(2.0), 1e-12,
                        "single-component within-family log determinant");
}

bool test_design_edges() {
    const auto empty = reml_design::coefficient_matrix<double>({}, "too many", "single");
    if (!check(empty.rows() == 0 && empty.cols() == 0,
               "coefficientMatrix with no labels is not empty")) return false;

    const std::map<std::string, int> no_rows;
    const reml_design::Matrix<double> no_environment(0, 0);
    const std::vector<reml_design::Matrix<double>> no_factors;
    const reml_design::Design<double> intercept_only =
        reml_design::construct_design<double>(3, no_rows, false, 0, {}, {}, false, 0,
                                              {}, {}, no_factors, no_environment);
    if (!check(intercept_only.column_count_ == 1 &&
                   intercept_only.matrix_.rows() == 3 &&
                   intercept_only.matrix_.cols() == 1,
               "intercept-only design has the wrong shape")) return false;
    for (int row = 0; row < 3; row++) {
        if (!check(intercept_only.matrix_(row, 0) == 1.0,
                   "intercept-only design is not all ones")) return false;
    }

    Eigen::MatrixXd factor(3, 2);
    factor << 1.0, 0.0, 0.0, 1.0, 1.0, 1.0;
    const std::vector<reml_design::Matrix<double>> factors{factor};
    const reml_design::Design<double> with_factor =
        reml_design::construct_design<double>(3, no_rows, false, 0, {}, {}, false, 0,
                                              {}, {}, factors, no_environment);
    if (!check(with_factor.column_count_ == 2 && with_factor.matrix_.cols() == 2,
               "environment-only design has the wrong shape")) return false;
    for (int row = 0; row < 3; row++) {
        if (!check(with_factor.matrix_(row, 1) == factor(row, 1),
                   "environment dummy column differs")) return false;
    }
    return true;
}

bool test_initialization_covariance_priors() {
    reml_initialization::Layout layout;
    layout.component_count_ = 5;
    layout.trait1_ = {0, 2};
    layout.trait2_ = {1, 3};
    layout.covariance_ = {4};
    const std::vector<double> proportions{0.2, 0.3, 0.2, 0.1, 0.4};

    reml_initialization::Vector<double> values(1);
    values[0] = -123.0;
    reml_initialization::initialize<double>({}, proportions, 2.0, 3.0, layout,
                                            values);
    const double expected_covariance = 0.4 * std::sqrt(2.0 * 3.0);
    return check(values.size() == 5, "covariance-prior initialization has the wrong size") &&
           expect_close(values[0], 0.4, 1e-12, "trait 1 first component") &&
           expect_close(values[2], 1.6, 1e-12, "trait 1 residual") &&
           expect_close(values[1], 0.6, 1e-12, "trait 2 first component") &&
           expect_close(values[3], 2.1, 1e-12, "trait 2 residual") &&
           expect_close(values[4], expected_covariance, 1e-12, "covariance component");
}

} // namespace

int main() {
    const std::filesystem::path directory = temp_directory();
    bool passed = true;
    passed = test_empty_sample_layout() && passed;
    passed = test_empty_prediction(directory) && passed;
    passed = test_empty_information() && passed;
    passed = test_empty_constraints_and_residual() && passed;
    passed = test_single_component_bending_and_family() && passed;
    passed = test_design_edges() && passed;
    passed = test_initialization_covariance_priors() && passed;
    std::filesystem::remove_all(directory);
    if (!passed) {
        std::cerr << "analysis.reml_branch_edges failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_branch_edges passed" << std::endl;
    return 0;
}
