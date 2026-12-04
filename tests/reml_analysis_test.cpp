#include "analysis/reml/REMLAnalysis.h"

#include "analysis/stat/Distributions.h"
#include "analysis/reml/REMLInversion.h"
#include "analysis/reml/REMLReport.h"

#include "analysis/grm/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

template <typename Actual, typename Expected>
bool expect_close(const Actual& actual, const Expected& expected, double tolerance,
                  const char* label) {
    const Eigen::MatrixXd actual_double = actual.template cast<double>();
    const Eigen::MatrixXd expected_double = expected.template cast<double>();
    if (actual_double.rows() != expected_double.rows() || actual_double.cols() != expected_double.cols()) {
        std::cerr << label << ": shape mismatch" << std::endl;
        return false;
    }
    const double scale = std::max(1.0, expected_double.norm());
    const double difference = (actual_double - expected_double).norm();
    if (difference <= tolerance * scale) return true;
    std::cerr << label << ": norm difference " << difference << " exceeds "
              << tolerance * scale << std::endl;
    return false;
}

bool expect_double(double actual, double expected, double tolerance,
                   const char* label) {
    const double scale = std::max(1.0, std::fabs(expected));
    if (std::fabs(actual - expected) <= tolerance * scale) return true;
    std::cerr << label << ": actual " << actual << ", expected " << expected
              << std::endl;
    return false;
}

template <typename Scalar>
double tolerance_for() {
    return std::is_same<Scalar, double>::value ? 1e-8 : 1e-4;
}

class CoutCapture {
  public:
    CoutCapture() : saved_(std::cout.rdbuf(stream_.rdbuf())) {
    }
    ~CoutCapture() {
        std::cout.rdbuf(saved_);
    }
    std::string str() const {
        return stream_.str();
    }

  private:
    std::ostringstream stream_;
    std::streambuf* saved_;
};

std::string read_file(const std::string& path) {
    std::ifstream input(path.c_str(), std::ios::binary);
    std::ostringstream content;
    content << input.rdbuf();
    return content.str();
}

bool file_exists(const std::string& path) {
    return std::filesystem::exists(path);
}

bool check_file(const std::string& path, const std::string& expected,
                const char* label) {
    const std::string actual = read_file(path);
    if (actual == expected) return true;
    std::istringstream actual_stream(actual);
    std::istringstream expected_stream(expected);
    std::string actual_line;
    std::string expected_line;
    int line = 0;
    while (std::getline(actual_stream, actual_line) && std::getline(expected_stream, expected_line)) {
        line++;
        if (actual_line != expected_line) {
            std::cerr << label << " line " << line << "\n  actual:   ["
                      << actual_line << "]\n  expected: [" << expected_line << "]"
                      << std::endl;
            return false;
        }
    }
    std::cerr << label << " differs after line " << line << " (actual "
              << actual.size() << " bytes, expected " << expected.size()
              << " bytes)" << std::endl;
    return false;
}

std::string make_work_directory() {
    const long long stamp = static_cast<long long>(
        std::chrono::steady_clock::now().time_since_epoch().count());
    const std::filesystem::path directory =
        std::filesystem::temp_directory_path() / ("gcta-reml-analysis-" + std::to_string(stamp));
    std::filesystem::create_directories(directory);
    return directory.string();
}

Eigen::MatrixXd ar1(int sample_count, double rho) {
    Eigen::MatrixXd matrix(sample_count, sample_count);
    for (int i = 0; i < sample_count; i++) {
        for (int j = 0; j < sample_count; j++) {
            matrix(i, j) = std::pow(rho, std::abs(i - j));
        }
    }
    return matrix;
}

// Stored dense components for the univariate scenarios. Positions 1 and 3 are
// decoys that the non-contiguous component list never reads.
std::vector<Eigen::MatrixXd> univariate_components(int sample_count) {
    std::vector<Eigen::MatrixXd> components(5);
    const int num_indi = sample_count;
    components[0] = ar1(num_indi, 0.35);
    components[1] = 0.10 * Eigen::MatrixXd::Identity(num_indi, num_indi);
    Eigen::MatrixXd second = ar1(num_indi, -0.20);
    components[2] = second;
    components[3] = 0.05 * Eigen::MatrixXd::Identity(num_indi, num_indi);
    components[4] = Eigen::MatrixXd::Identity(num_indi, num_indi);
    return components;
}

Eigen::MatrixXd univariate_covariates(int sample_count) {
    Eigen::MatrixXd covariates(sample_count, 2);
    for (int i = 0; i < sample_count; i++) {
        covariates(i, 0) = 1.0;
        covariates(i, 1) = std::cos(0.31 * i);
    }
    return covariates;
}

Eigen::VectorXd univariate_phenotype(int sample_count) {
    Eigen::VectorXd phenotype(sample_count);
    for (int i = 0; i < sample_count; i++) {
        phenotype[i] = std::sin(0.9 * i) + 0.3 * std::cos(0.2 * i);
    }
    return phenotype;
}

double phenotypic_variance(const Eigen::VectorXd& phenotype) {
    const Eigen::VectorXd centered = phenotype.array() - phenotype.mean();
    return centered.squaredNorm() / (phenotype.size() - 1.0);
}

struct DenseModel {
    Eigen::MatrixXd covariance_;
    Eigen::MatrixXd inverse_v_;
    Eigen::MatrixXd inverse_vx_;
    Eigen::MatrixXd inverse_xt_vx_;
    Eigen::MatrixXd projection_;
    Eigen::VectorXd py_;
    double logdet_v_ = 0.0;
    double logdet_x_ = 0.0;
    double log_likelihood_ = 0.0;
};

// Independent restatement of V = sum(v_i A_i), its inverse and log
// determinant, B = Vi X, C = (X' Vi X)^-1, P = Vi - B C B', and the restricted
// log likelihood.
DenseModel build_dense_model(const std::vector<Eigen::MatrixXd>& components,
                             const std::vector<int>& indices,
                             const Eigen::MatrixXd& covariates,
                             const Eigen::VectorXd& phenotype,
                             const Eigen::VectorXd& variance) {
    DenseModel model;
    const auto sample_count = static_cast<int>(phenotype.size());
    model.covariance_ = Eigen::MatrixXd::Zero(sample_count, sample_count);
    for (std::size_t i = 0; i < indices.size(); i++) {
        model.covariance_ += variance[i] * components[indices[i]];
    }
    Eigen::LLT<Eigen::MatrixXd> decomposition(model.covariance_);
    model.logdet_v_ =
        2.0 * decomposition.matrixLLT().diagonal().array().log().sum();
    model.inverse_v_ =
        decomposition.solve(Eigen::MatrixXd::Identity(sample_count, sample_count));
    model.inverse_vx_ = model.inverse_v_ * covariates;
    model.inverse_xt_vx_ = covariates.transpose() * model.inverse_vx_;
    Eigen::LLT<Eigen::MatrixXd> covariate_decomposition(model.inverse_xt_vx_);
    model.logdet_x_ =
        2.0 * covariate_decomposition.matrixLLT().diagonal().array().log().sum();
    model.inverse_xt_vx_ = covariate_decomposition.solve(
        Eigen::MatrixXd::Identity(covariates.cols(), covariates.cols()));
    model.projection_ = model.inverse_v_ - model.inverse_vx_ * model.inverse_xt_vx_ * model.inverse_vx_.transpose();
    model.py_ = model.projection_ * phenotype;
    model.log_likelihood_ = -0.5 * ((model.logdet_x_ + model.logdet_v_) + phenotype.dot(model.py_));
    return model;
}

Eigen::MatrixXd fisher_information(const Eigen::MatrixXd& projection,
                                   const std::vector<Eigen::MatrixXd>& components,
                                   const std::vector<int>& indices) {
    const auto component_count = static_cast<int>(indices.size());
    std::vector<Eigen::MatrixXd> products(component_count);
    for (int i = 0; i < component_count; i++) {
        products[i] = projection * components[indices[i]];
    }
    Eigen::MatrixXd information(component_count, component_count);
    for (int i = 0; i < component_count; i++) {
        for (int j = 0; j <= i; j++) {
            const double value = (products[i] * products[j]).trace();
            information(i, j) = information(j, i) = value;
        }
    }
    return information;
}

// Restates the average-information matrix: entry (i,j) is
// 0.5 * (A_i Py)' P (A_j Py).
Eigen::MatrixXd average_information(const Eigen::MatrixXd& projection,
                                    const std::vector<Eigen::MatrixXd>& components,
                                    const std::vector<int>& indices,
                                    const Eigen::VectorXd& py) {
    const auto component_count = static_cast<int>(indices.size());
    std::vector<Eigen::VectorXd> products(component_count);
    for (int i = 0; i < component_count; i++) {
        products[i] = components[indices[i]] * py;
    }
    Eigen::MatrixXd information(component_count, component_count);
    for (int i = 0; i < component_count; i++) {
        for (int j = 0; j <= i; j++) {
            const double value =
                0.5 * products[i].dot(projection * products[j]);
            information(i, j) = information(j, i) = value;
        }
    }
    return information;
}

Eigen::VectorXd expectation_maximization_update(
    const DenseModel& model, const std::vector<Eigen::MatrixXd>& components,
    const std::vector<int>& indices, const Eigen::VectorXd& variance,
    int sample_count) {
    Eigen::VectorXd updated = variance;
    for (std::size_t i = 0; i < indices.size(); i++) {
        const Eigen::MatrixXd& component = components[indices[i]];
        const double trace = (model.projection_ * component).trace();
        const double score = model.py_.dot(component * model.py_);
        updated[i] -= variance[i] * variance[i] * (trace - score) / sample_count;
    }
    return updated;
}

struct AiStep {
    Eigen::VectorXd variance_;
    Eigen::MatrixXd information_;
};

// One AI step from the initial state as the optimizer takes it: the step is
// shortened to 0.316 while the previous log-likelihood gap is above one.
AiStep average_information_step(const DenseModel& model,
                                const std::vector<Eigen::MatrixXd>& components,
                                const std::vector<int>& indices,
                                const Eigen::VectorXd& variance,
                                int sample_count, double previous_difference) {
    AiStep step;
    const auto component_count = static_cast<int>(indices.size());
    Eigen::VectorXd traces(component_count);
    Eigen::VectorXd scores(component_count);
    for (int i = 0; i < component_count; i++) {
        const Eigen::MatrixXd& component = components[indices[i]];
        traces[i] = (model.projection_ * component).trace();
        scores[i] = model.py_.dot(component * model.py_);
    }
    scores = -0.5 * (traces - scores);
    step.information_ = average_information(model.projection_, components, indices,
                                            model.py_);
    Eigen::LLT<Eigen::MatrixXd> decomposition(step.information_);
    step.information_ = decomposition.solve(
        Eigen::MatrixXd::Identity(component_count, component_count));
    const double step_scale = previous_difference > 1.0 ? 0.316 : 1.0;
    step.variance_ = variance + step_scale * (step.information_ * scores);
    return step;
}

struct SummaryOracle {
    double vp1_estimate_ = 0.0;
    double vp1_variance_ = 0.0;
    double vp2_estimate_ = 0.0;
    double vp2_variance_ = 0.0;
    Eigen::VectorXd hsq_estimate_;
    Eigen::VectorXd hsq_variance_;
};

struct VarianceLayoutOracle {
    std::vector<int> trait1_;
    std::vector<int> trait2_;
    std::vector<int> covariance_;
};

VarianceLayoutOracle univariate_layout(int component_count) {
    VarianceLayoutOracle layout;
    layout.trait1_.resize(component_count);
    for (int i = 0; i < component_count; i++) layout.trait1_[i] = i;
    return layout;
}

// Independent restatement of Vp, its sampling variance and the
// delta-method heritability variance.
SummaryOracle build_summary_oracle(const Eigen::VectorXd& variance,
                                   const Eigen::MatrixXd& information,
                                   const VarianceLayoutOracle& layout) {
    SummaryOracle summary;
    for (int i : layout.trait1_) {
        summary.vp1_estimate_ += variance[i];
        for (int j : layout.trait1_) summary.vp1_variance_ += information(i, j);
    }
    for (int i : layout.trait2_) {
        summary.vp2_estimate_ += variance[i];
        for (int j : layout.trait2_) summary.vp2_variance_ += information(i, j);
    }
    summary.hsq_estimate_ = Eigen::VectorXd::Zero(variance.size());
    summary.hsq_variance_ = Eigen::VectorXd::Zero(variance.size());
    const int component_count = static_cast<int>(variance.size());
    for (int component = 0; component < component_count; component++) {
        const auto trait1 =
            std::find(layout.trait1_.begin(), layout.trait1_.end(), component);
        const auto trait2 =
            std::find(layout.trait2_.begin(), layout.trait2_.end(), component);
        double vp = 0.0;
        double vp_variance = 0.0;
        std::vector<int> trait;
        if (trait1 != layout.trait1_.end()) {
            vp = summary.vp1_estimate_;
            vp_variance = summary.vp1_variance_;
            trait = layout.trait1_;
        } else if (trait2 != layout.trait2_.end()) {
            vp = summary.vp2_estimate_;
            vp_variance = summary.vp2_variance_;
            trait = layout.trait2_;
        } else {
            continue;
        }
        double covariance = 0.0;
        for (int j : trait) covariance += information(component, j);
        const double value = variance[component];
        summary.hsq_estimate_[component] = value / vp;
        summary.hsq_variance_[component] = (value / vp) * (value / vp) * (information(component, component) / (value * value) + vp_variance / (vp * vp) - 2.0 * covariance / (value * vp));
    }
    return summary;
}

double sum_heritability_variance(const Eigen::VectorXd& variance,
                                 const Eigen::MatrixXd& information,
                                 const SummaryOracle& summary) {
    const auto component_count = static_cast<int>(variance.size());
    double total = 0.0;
    double total_variance = 0.0;
    double covariance = 0.0;
    for (int i = 0; i < component_count - 1; i++) {
        total += variance[i];
        for (int j = 0; j < component_count - 1; j++) {
            total_variance += information(i, j);
        }
        for (int j = 0; j < component_count; j++) covariance += information(i, j);
    }
    const double vp = summary.vp1_estimate_;
    const double vp_variance = summary.vp1_variance_;
    return (total / vp) * (total / vp) * (total_variance / (total * total) + vp_variance / (vp * vp) - 2.0 * covariance / (total * vp));
}

struct CorrelationOracle {
    std::vector<std::string> names_;
    std::vector<double> estimates_;
    std::vector<double> variances_;
};

CorrelationOracle build_correlation_oracle(const Eigen::VectorXd& variance,
                                           const Eigen::MatrixXd& information,
                                           const VarianceLayoutOracle& layout) {
    CorrelationOracle correlation;
    const int component_count = static_cast<int>(layout.trait1_.size()) - 1;
    for (int i = 0; i < component_count; i++) {
        const double v1 = variance[layout.trait1_[i]];
        const double v2 = variance[layout.trait2_[i]];
        const double covariance_value = variance[layout.covariance_[i]];
        const double var_v1 = information(layout.trait1_[i], layout.trait1_[i]);
        const double var_v2 = information(layout.trait2_[i], layout.trait2_[i]);
        const double var_c = information(layout.covariance_[i], layout.covariance_[i]);
        const double cov_v1_v2 =
            information(layout.trait1_[i], layout.trait2_[i]);
        const double cov_v1c =
            information(layout.trait1_[i], layout.covariance_[i]);
        const double cov_v2c =
            information(layout.trait2_[i], layout.covariance_[i]);
        double estimate = 0.0;
        double estimate_variance = 0.0;
        if (v1 * v2 > 0) {
            estimate = std::sqrt(v1 * v2);
            if (estimate > 0) estimate = covariance_value / estimate;
            estimate_variance = estimate * estimate * (var_v1 / (4.0 * v1 * v1) + var_v2 / (4.0 * v2 * v2) + var_c / (covariance_value * covariance_value) + cov_v1_v2 / (2.0 * v1 * v2) - cov_v1c / (v1 * covariance_value) - cov_v2c / (v2 * covariance_value));
        }
        correlation.names_.push_back(component_count == 1
                                         ? "rG"
                                         : "rG" + std::to_string(i + 1));
        correlation.estimates_.push_back(estimate);
        correlation.variances_.push_back(estimate_variance);
    }
    return correlation;
}

std::string format_univariate_report(
    const std::vector<std::string>& variable_names,
    const Eigen::VectorXd& variance, const Eigen::VectorXd& standard_errors,
    double vp_estimate, double vp_standard_error,
    const std::vector<std::string>& heritability_names,
    const Eigen::VectorXd& heritability_estimate,
    const Eigen::VectorXd& heritability_standard_error, bool has_sum,
    double sum_estimate, double sum_standard_error, bool estimate_fixed_effects,
    const Eigen::VectorXd& fixed_effects,
    const Eigen::VectorXd& fixed_standard_errors, double log_likelihood,
    bool has_reduced_model, double reduced_log_likelihood, double likelihood_ratio,
    int degrees_of_freedom, double p_value, int sample_count) {
    std::ostringstream report;
    report << "Source\tVariance\tSE" << std::setiosflags(std::ios::fixed)
           << std::setprecision(6) << std::endl;
    const int num_variance_components = static_cast<int>(variance.size());
    for (int i = 0; i < num_variance_components; i++) {
        report << variable_names[i] << "\t" << variance[i] << "\t"
               << standard_errors[i] << std::endl;
    }
    report << "Vp\t" << vp_estimate << "\t" << vp_standard_error << std::endl;
    const int num_heritability_values =
        static_cast<int>(heritability_estimate.size());
    for (int i = 0; i < num_heritability_values; i++) {
        report << heritability_names[i] << "\t" << heritability_estimate[i]
               << "\t" << heritability_standard_error[i] << std::endl;
    }
    if (has_sum) {
        report << "\nSum of V(G)/Vp\t" << sum_estimate << "\t"
               << sum_standard_error << std::endl;
    }
    report << "logL\t" << std::setprecision(3) << log_likelihood << std::endl;
    if (has_reduced_model) {
        report << "logL0\t" << std::setprecision(3) << reduced_log_likelihood
               << std::endl;
        report << "LRT\t" << std::setprecision(3) << likelihood_ratio << std::endl;
        report << "df\t" << std::setprecision(1) << degrees_of_freedom << std::endl;
        report << "Pval\t" << std::scientific << std::setprecision(4) << p_value
               << std::fixed << std::endl;
    }
    report << "n\t" << sample_count << std::endl;
    if (estimate_fixed_effects) {
        report << "\nFix_eff\tSE" << std::endl;
        const int num_fixed_effects = static_cast<int>(fixed_effects.size());
        for (int i = 0; i < num_fixed_effects; i++) {
            report << std::setprecision(6) << fixed_effects[i] << "\t"
                   << fixed_standard_errors[i] << std::endl;
        }
    }
    return report.str();
}

std::string format_bivariate_report(
    const std::vector<std::string>& variable_names,
    const Eigen::VectorXd& variance, const Eigen::VectorXd& standard_errors,
    double vp1_estimate, double vp1_standard_error, double vp2_estimate,
    double vp2_standard_error,
    const std::vector<std::string>& heritability_names,
    const std::vector<double>& heritability_estimate,
    const std::vector<double>& heritability_standard_error,
    const CorrelationOracle& correlation, double log_likelihood,
    bool has_fixed_correlation, double fixed_log_likelihood,
    const std::vector<double>& fixed_values, double likelihood_ratio,
    double p_value, int sample_count, bool estimate_fixed_effects,
    const Eigen::VectorXd& fixed_effects,
    const Eigen::VectorXd& fixed_standard_errors) {
    std::ostringstream report;
    report << "Source\tVariance\tSE" << std::setiosflags(std::ios::fixed)
           << std::setprecision(6) << std::endl;
    const int num_variance_components = static_cast<int>(variance.size());
    for (int i = 0; i < num_variance_components; i++) {
        report << variable_names[i] << "\t" << variance[i] << "\t"
               << standard_errors[i] << std::endl;
    }
    report << "Vp_tr1\t" << vp1_estimate << "\t" << vp1_standard_error << std::endl;
    report << "Vp_tr2\t" << vp2_estimate << "\t" << vp2_standard_error << std::endl;
    for (std::size_t i = 0; i < heritability_names.size(); i++) {
        report << heritability_names[i] << "\t" << heritability_estimate[i]
               << "\t" << heritability_standard_error[i] << std::endl;
    }
    for (std::size_t i = 0; i < correlation.names_.size(); i++) {
        report << correlation.names_[i] << "\t" << correlation.estimates_[i]
               << "\t" << std::sqrt(correlation.variances_[i]) << std::endl;
    }
    report << "logL\t" << std::setprecision(3) << log_likelihood << std::endl;
    if (has_fixed_correlation) {
        report << "logL0\t" << std::setprecision(3) << fixed_log_likelihood
               << " (when rG fixed at ";
        const int num_fixed_values = static_cast<int>(fixed_values.size()) - 1;
        for (int i = 0; i < num_fixed_values; i++) {
            report << fixed_values[i] << "\t";
        }
        report << fixed_values[fixed_values.size() - 1] << ")" << std::endl;
        report << "LRT\t" << std::setprecision(3) << likelihood_ratio << std::endl;
        report << "df\t" << std::setprecision(1) << fixed_values.size()
               << std::endl;
        report << "Pval\t" << std::scientific << std::setprecision(4) << p_value
               << std::fixed << " (one-tailed test)" << std::endl;
    }
    report << "n\t" << sample_count << std::endl;
    if (estimate_fixed_effects) {
        report << "\nFix_eff\tSE" << std::endl;
        const int num_fixed_effects = static_cast<int>(fixed_effects.size());
        for (int i = 0; i < num_fixed_effects; i++) {
            report << std::setprecision(6) << fixed_effects[i] << "\t"
                   << fixed_standard_errors[i] << std::endl;
        }
    }
    return report.str();
}

std::string format_individual_effects(
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids, const std::vector<int>& keep,
    const Eigen::VectorXd& py, const Eigen::VectorXd& variance,
    const Eigen::MatrixXd& random_effects) {
    std::ostringstream output;
    for (std::size_t i = 0; i < keep.size(); i++) {
        output << family_ids[keep[i]] << "\t" << individual_ids[keep[i]] << "\t";
        const int num_variance_components =
            static_cast<int>(variance.size());
        for (int j = 0; j < num_variance_components; j++) {
            output << std::setprecision(6) << py[i] * variance[j] << "\t"
                   << random_effects(i, j) << "\t";
        }
        output << std::endl;
    }
    return output.str();
}

std::string format_cross_validated_effects(
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids, const std::vector<int>& keep,
    const Eigen::MatrixXd& b_blups, const Eigen::MatrixXd& cv_blups) {
    std::ostringstream output;
    for (std::size_t i = 0; i < keep.size(); i++) {
        output << family_ids[keep[i]] << "\t" << individual_ids[keep[i]] << "\t";
        for (int j = 0; j < b_blups.cols(); j++) {
            output << std::setprecision(6) << b_blups(i, j) << "\t"
                   << cv_blups(i, j) << "\t";
        }
        output << std::endl;
    }
    return output.str();
}

struct CrossValidationOracle {
    Eigen::VectorXd fixed_effects_;
    Eigen::MatrixXd b_blups_;
    Eigen::MatrixXd cv_blups_;
};

// Independent leave-one-out restatement of REML cross-validation.
CrossValidationOracle build_cross_validation_oracle(
    const DenseModel& model, const std::vector<Eigen::MatrixXd>& components,
    const std::vector<int>& indices, const Eigen::MatrixXd& covariates,
    const Eigen::VectorXd& phenotype, const Eigen::VectorXd& variance) {
    CrossValidationOracle prediction;
    const auto sample_count = static_cast<int>(phenotype.size());
    const auto component_count = static_cast<int>(indices.size());
    const Eigen::MatrixXd xt =
        model.inverse_xt_vx_ * model.inverse_vx_.transpose();
    prediction.fixed_effects_ = xt * phenotype;
    const Eigen::MatrixXd x_projection = covariates * xt;
    const Eigen::VectorXd projection_diagonal = x_projection.diagonal();
    const Eigen::VectorXd fixed_effect_prediction = x_projection * phenotype;
    const Eigen::VectorXd leave_one_out =
        (fixed_effect_prediction - projection_diagonal.cwiseProduct(phenotype))
            .array() /
        (1.0 - projection_diagonal.array());
    const Eigen::VectorXd residual = phenotype - leave_one_out;
    const Eigen::VectorXd centered =
        residual.array() - residual.mean();
    const Eigen::VectorXd base = model.inverse_v_ * centered;
    prediction.b_blups_.resize(sample_count, component_count);
    prediction.cv_blups_.resize(sample_count, component_count);
    for (int i = 0; i < component_count; i++) {
        const Eigen::MatrixXd& component = components[indices[i]];
        prediction.b_blups_.col(i) = base * variance[i];
        const Eigen::VectorXd blup = component * prediction.b_blups_.col(i);
        Eigen::VectorXd diagonal(sample_count);
        for (int j = 0; j < sample_count; j++) {
            diagonal[j] = component.col(j).dot(model.inverse_v_.col(j)) * variance[i];
        }
        prediction.cv_blups_.col(i) =
            (blup - diagonal.cwiseProduct(centered)).array() / (1.0 - diagonal.array());
    }
    return prediction;
}

using SparseD = Eigen::SparseMatrix<double, Eigen::ColMajor, long long>;

Eigen::MatrixXd dense_of(const SparseD& sparse) {
    return Eigen::MatrixXd(sparse);
}

SparseD tridiagonal_component(int sample_count) {
    std::vector<Eigen::Triplet<double, long long>> triplets;
    for (int i = 0; i < sample_count; i++) {
        triplets.emplace_back(i, i, 1.0);
        if (i + 1 < sample_count) {
            triplets.emplace_back(i, i + 1, 0.15);
            triplets.emplace_back(i + 1, i, 0.15);
        }
    }
    SparseD matrix(sample_count, sample_count);
    matrix.setFromTriplets(triplets.begin(), triplets.end());
    return matrix;
}

SparseD identity_component(int sample_count) {
    SparseD matrix(sample_count, sample_count);
    matrix.setIdentity();
    return matrix;
}

template <typename Scalar>
std::vector<reml_analysis::Matrix<Scalar>> cast_dense(
    const std::vector<Eigen::MatrixXd>& input) {
    std::vector<reml_analysis::Matrix<Scalar>> result(input.size());
    for (std::size_t i = 0; i < input.size(); i++) {
        result[i] = input[i].template cast<Scalar>();
    }
    return result;
}

template <typename Scalar>
reml_analysis::Components<Scalar> cast_sparse(const std::vector<SparseD>& input) {
    reml_analysis::Components<Scalar> result(input.size());
    for (std::size_t i = 0; i < input.size(); i++) {
        result[i] = input[i].template cast<Scalar>();
    }
    return result;
}

template <typename Scalar>
struct Harness {
    using Matrix = reml_analysis::Matrix<Scalar>;
    using Vector = reml_analysis::Vector<Scalar>;
    using Components = reml_analysis::Components<Scalar>;

    std::vector<Matrix> components_;
    std::vector<int> component_indices_;
    std::vector<int> reduced_component_indices_;
    Matrix covariates_;
    Vector phenotype_;
    std::vector<std::string> variable_names_;
    std::vector<std::string> heritability_names_;
    int sample_count_ = 0;
    double phenotypic_variance_ = 0.0;
    double second_phenotypic_variance_ = 0.0;
    std::vector<double> prior_proportions_;
    std::vector<double> prior_variances_;
    bool bivariate_ = false;
    bool within_family_ = false;
    bool ignore_residual_covariance_ = false;
    bool no_correlation_constraint_ = false;
    int max_iterations_ = 1;
    bool fixed_variance_ = false;
    bool force_converge_ = false;
    bool no_converge_ = false;
    bool allow_constrained_run_ = false;
    reml_inversion::Policy inversion_{0, 0, 0.01};
    Matrix inverse_v_;
    Matrix projection_;
    int method_ = 0;
    bool information_not_invertible_ = false;
    int v_inverse_method_ = 0;
    Components components_sparse_;
    Components original_components_sparse_;
    std::vector<std::vector<int>> layout_;
    std::vector<std::vector<int>> previous_layout_;
    std::vector<double> fixed_correlation_values_;
    bool predict_random_effects_ = false;
    bool estimate_fixed_effects_ = false;
    bool estimate_fixed_effect_variance_ = false;
    bool no_constraint_ = false;
    bool no_likelihood_ratio_test_ = false;
    bool association_only_ = false;
    bool cross_validation_ = false;
    Vector fixed_effects_;
    reml_report::CaseControl trait1_;
    reml_report::CaseControl trait2_;
    std::vector<std::string> family_ids_;
    std::vector<std::string> individual_ids_;
    std::vector<int> keep_;
    std::string output_prefix_;
};

template <typename Scalar>
reml_analysis::Input<Scalar> make_input(Harness<Scalar>& harness) {
    return reml_analysis::Input<Scalar>{
        harness.components_,
        harness.component_indices_,
        harness.reduced_component_indices_,
        harness.covariates_,
        harness.phenotype_,
        harness.variable_names_,
        harness.heritability_names_,
        harness.sample_count_,
        harness.phenotypic_variance_,
        harness.second_phenotypic_variance_,
        harness.prior_proportions_,
        harness.prior_variances_,
        harness.bivariate_,
        harness.within_family_,
        harness.ignore_residual_covariance_,
        harness.no_correlation_constraint_,
        harness.max_iterations_,
        harness.fixed_variance_,
        harness.force_converge_,
        harness.no_converge_,
        harness.allow_constrained_run_,
        harness.inversion_,
        harness.inverse_v_,
        harness.projection_,
        harness.method_,
        harness.information_not_invertible_,
        harness.v_inverse_method_,
        harness.components_sparse_,
        harness.original_components_sparse_,
        harness.layout_,
        harness.previous_layout_,
        harness.fixed_correlation_values_,
        harness.predict_random_effects_,
        harness.estimate_fixed_effects_,
        harness.estimate_fixed_effect_variance_,
        harness.no_constraint_,
        harness.no_likelihood_ratio_test_,
        harness.association_only_,
        harness.cross_validation_,
        harness.fixed_effects_,
        harness.trait1_,
        harness.trait2_,
        harness.family_ids_,
        harness.individual_ids_,
        harness.keep_,
        harness.output_prefix_};
}

template <typename Scalar>
Eigen::MatrixXd dense_sparse(const reml_analysis::Sparse<Scalar>& sparse) {
    return Eigen::MatrixXd(sparse.template toDense().template cast<double>());
}

SparseD to_sparse(const Eigen::MatrixXd& dense) {
    std::vector<Eigen::Triplet<double, long long>> triplets;
    for (int j = 0; j < dense.cols(); j++) {
        for (int i = 0; i < dense.rows(); i++) {
            if (dense(i, j) != 0.0) triplets.emplace_back(i, j, dense(i, j));
        }
    }
    SparseD sparse(dense.rows(), dense.cols());
    sparse.setFromTriplets(triplets.begin(), triplets.end());
    return sparse;
}

template <typename Scalar>
void fill_identifiers(Harness<Scalar>& harness) {
    for (int i = 0; i < harness.sample_count_; i++) {
        harness.family_ids_.push_back("F" + std::to_string(i));
        harness.individual_ids_.push_back("I" + std::to_string(i));
        harness.keep_.push_back(i);
    }
}

template <typename Scalar>
bool test_dense_full_and_reduced(const std::string& work, bool with_cross_validation) {
    const int sample_count = 20;
    const std::vector<Eigen::MatrixXd> components =
        univariate_components(sample_count);
    const std::vector<int> full = {0, 2, 4};
    const std::vector<int> reduced = {2, 4};
    const Eigen::MatrixXd covariates = univariate_covariates(sample_count);
    const Eigen::VectorXd phenotype = univariate_phenotype(sample_count);
    const Eigen::VectorXd priors =
        (Eigen::VectorXd(3) << 0.80, 0.25, 0.70).finished();
    const Eigen::VectorXd reduced_initial = Eigen::VectorXd::Constant(
        2, phenotypic_variance(phenotype) / 2.0);

    const DenseModel full_model =
        build_dense_model(components, full, covariates, phenotype, priors);
    const DenseModel reduced_model = build_dense_model(
        components, reduced, covariates, phenotype, reduced_initial);
    const Eigen::MatrixXd fisher =
        fisher_information(full_model.projection_, components, full);
    Eigen::LLT<Eigen::MatrixXd> fisher_decomposition(fisher);
    if (!check(fisher_decomposition.info() == Eigen::Success,
               "A/B Fisher information is not positive definite")) {
        return false;
    }
    const Eigen::MatrixXd full_information = 2.0 * fisher_decomposition.solve(
                                                       Eigen::MatrixXd::Identity(3, 3));

    const double tolerance = tolerance_for<Scalar>();
    bool success = true;
    success = check((full_model.inverse_v_ - reduced_model.inverse_v_).norm() > 1e-3 * std::max(1.0, full_model.inverse_v_.norm()),
                    "A/B full and reduced inverse V cannot be distinguished") &&
              success;
    success = check(std::fabs(full_model.log_likelihood_ - reduced_model.log_likelihood_) > 1e-6,
                    "A/B full and reduced likelihoods cannot be distinguished") &&
              success;

    const SummaryOracle summary =
        build_summary_oracle(priors, full_information, univariate_layout(3));
    Eigen::VectorXd standard_errors(3);
    for (int i = 0; i < 3; i++) {
        standard_errors[i] = std::sqrt(full_information(i, i));
    }
    Eigen::VectorXd hsq_estimate(2);
    Eigen::VectorXd hsq_standard_error(2);
    for (int i = 0; i < 2; i++) {
        hsq_estimate[i] = summary.hsq_estimate_[i];
        hsq_standard_error[i] = std::sqrt(summary.hsq_variance_[i]);
    }
    const double sum_estimate = (priors[0] + priors[1]) / summary.vp1_estimate_;
    const double sum_variance =
        sum_heritability_variance(priors, full_information, summary);
    const Eigen::VectorXd fixed_effects = full_model.inverse_xt_vx_ * (full_model.inverse_vx_.transpose() * phenotype);
    Eigen::VectorXd fixed_standard_errors(2);
    for (int i = 0; i < 2; i++) {
        fixed_standard_errors[i] = std::sqrt(full_model.inverse_xt_vx_(i, i));
    }
    const double likelihood_ratio = std::max(
        0.0, 2.0 * (full_model.log_likelihood_ - reduced_model.log_likelihood_));
    const double p_value =
        0.5 * distributions::chi_square_upper(1.0, likelihood_ratio);

    const std::string expected_report = format_univariate_report(
        {"V(G1)", "V(G2)", "V(e)"}, priors, standard_errors,
        summary.vp1_estimate_, std::sqrt(summary.vp1_variance_),
        {"V(G1)/Vp", "V(G2)/Vp"}, hsq_estimate, hsq_standard_error, true,
        sum_estimate, std::sqrt(sum_variance), true, fixed_effects,
        fixed_standard_errors, full_model.log_likelihood_, true,
        reduced_model.log_likelihood_, likelihood_ratio, 1, p_value, sample_count);

    Eigen::MatrixXd u_full(sample_count, 3);
    for (int j = 0; j < 3; j++) {
        u_full.col(j) = components[full[j]] * full_model.py_ * priors[j];
    }

    Harness<Scalar> harness;
    harness.components_ = cast_dense<Scalar>(components);
    harness.component_indices_ = full;
    harness.reduced_component_indices_ = reduced;
    harness.covariates_ = covariates.cast<Scalar>();
    harness.phenotype_ = phenotype.cast<Scalar>();
    harness.variable_names_ = {"V(G1)", "V(G2)", "V(e)", "unused3", "unused4"};
    harness.heritability_names_ = {"V(G1)/Vp", "V(G2)/Vp"};
    harness.sample_count_ = sample_count;
    harness.prior_variances_ = {0.80, 0.25, 0.70};
    harness.max_iterations_ = 1;
    harness.method_ = 1;
    harness.fixed_variance_ = true;
    harness.inversion_ = reml_inversion::Policy{0, 0, 0.01};
    harness.predict_random_effects_ = true;
    harness.estimate_fixed_effects_ = true;
    harness.cross_validation_ = with_cross_validation;
    harness.trait1_ = reml_report::CaseControl{false, 0.0, -1.0};
    harness.trait2_ = reml_report::CaseControl{false, 0.0, -1.0};
    fill_identifiers(harness);
    harness.output_prefix_ =
        work + (with_cross_validation ? "/scenario_b" : "/scenario_a");

    const reml_analysis::Result<Scalar> result =
        reml_analysis::run(make_input(harness));

    success = expect_double(harness.phenotypic_variance_,
                            phenotypic_variance(phenotype), tolerance,
                            "A/B did not recompute the phenotypic variance") &&
              success;
    success = expect_close(result.variance_, priors, tolerance,
                           "A/B returned full variance") &&
              success;
    success = check(harness.method_ == 2,
                    "A/B did not leave the reduced run's method") &&
              success;
    success = expect_close(harness.fixed_effects_, fixed_effects, tolerance,
                           "A/B fixed effects") &&
              success;
    if (with_cross_validation) {
        success = expect_close(harness.inverse_v_, full_model.inverse_v_, tolerance,
                               "B restored full inverse V") &&
                  success;
        success = expect_close(harness.projection_, full_model.projection_, tolerance,
                               "B restored full projection") &&
                  success;
        const CrossValidationOracle cv = build_cross_validation_oracle(
            full_model, components, full, covariates, phenotype, priors);
        success = expect_close(cv.fixed_effects_, fixed_effects, tolerance,
                               "B cross-validation fixed effects") &&
                  success;
        if constexpr (std::is_same<Scalar, double>::value) {
            const std::string expected_cross_validation =
                format_cross_validated_effects(harness.family_ids_,
                                               harness.individual_ids_,
                                               harness.keep_, cv.b_blups_,
                                               cv.cv_blups_);
            success = check_file(harness.output_prefix_ + ".indi.cvblp",
                                 expected_cross_validation,
                                 "B .indi.cvblp") &&
                      success;
        }
    } else {
        success = expect_close(harness.inverse_v_, reduced_model.inverse_v_, tolerance,
                               "A final inverse V is not the reduced state") &&
                  success;
        success = expect_close(harness.projection_, reduced_model.projection_,
                               tolerance,
                               "A final projection is not the reduced state") &&
                  success;
        success = check(!file_exists(harness.output_prefix_ + ".indi.cvblp"),
                        "A wrote a cross-validation file") &&
                  success;
    }

    if constexpr (std::is_same<Scalar, double>::value) {
        success = check_file(harness.output_prefix_ + ".hsq", expected_report,
                             "A/B .hsq") &&
                  success;
        const std::string expected_individual_file = format_individual_effects(
            harness.family_ids_, harness.individual_ids_, harness.keep_,
            full_model.py_, priors, u_full);
        success = check_file(harness.output_prefix_ + ".indi.blp",
                             expected_individual_file, "A/B .indi.blp") &&
                  success;
    }
    return success;
}

template <typename Scalar>
bool test_association_only(const std::string& work) {
    const int sample_count = 20;
    const std::vector<Eigen::MatrixXd> components =
        univariate_components(sample_count);
    const std::vector<int> full = {0, 2, 4};
    const Eigen::MatrixXd covariates = univariate_covariates(sample_count);
    const Eigen::VectorXd phenotype = univariate_phenotype(sample_count);
    const double tolerance = tolerance_for<Scalar>();

    const Eigen::VectorXd initial = Eigen::VectorXd::Constant(
        3, phenotypic_variance(phenotype) / 3.0);
    const DenseModel initial_model =
        build_dense_model(components, full, covariates, phenotype, initial);
    const Eigen::VectorXd expected = expectation_maximization_update(
        initial_model, components, full, initial, sample_count);
    const Eigen::VectorXd fixed_effects = initial_model.inverse_xt_vx_ * (initial_model.inverse_vx_.transpose() * phenotype);

    Harness<Scalar> harness;
    harness.components_ = cast_dense<Scalar>(components);
    harness.component_indices_ = full;
    harness.covariates_ = covariates.cast<Scalar>();
    harness.phenotype_ = phenotype.cast<Scalar>();
    harness.variable_names_ = {"V(G1)", "V(G2)", "V(e)", "unused3", "unused4"};
    harness.heritability_names_ = {"V(G1)/Vp", "V(G2)/Vp"};
    harness.sample_count_ = sample_count;
    harness.max_iterations_ = 1;
    harness.method_ = 0;
    harness.no_constraint_ = true;
    harness.no_likelihood_ratio_test_ = true;
    harness.association_only_ = true;
    harness.predict_random_effects_ = true;
    harness.estimate_fixed_effects_ = true;
    harness.cross_validation_ = true;
    harness.trait1_ = reml_report::CaseControl{false, 0.0, -1.0};
    harness.trait2_ = reml_report::CaseControl{false, 0.0, -1.0};
    fill_identifiers(harness);
    harness.output_prefix_ = work + "/scenario_d_association";

    const reml_analysis::Result<Scalar> first =
        reml_analysis::run(make_input(harness));

    bool success = true;
    success = expect_close(first.variance_, expected, tolerance,
                           "D association-only EM variance") &&
              success;
    success = check(harness.method_ == 2,
                    "D first association run did not leave method 2") &&
              success;
    success = expect_close(harness.inverse_v_, initial_model.inverse_v_, tolerance,
                           "D association-only inverse V") &&
              success;
    success = expect_close(harness.projection_, initial_model.projection_, tolerance,
                           "D association-only projection") &&
              success;
    success = expect_close(harness.fixed_effects_, fixed_effects, tolerance,
                           "D association-only fixed effects") &&
              success;
    success = check(!file_exists(harness.output_prefix_ + ".hsq"),
                    "D association-only wrote a report") &&
              success;
    success = check(!file_exists(harness.output_prefix_ + ".indi.blp"),
                    "D association-only wrote individual effects") &&
              success;
    success = check(!file_exists(harness.output_prefix_ + ".indi.cvblp"),
                    "D association-only wrote cross-validation effects") &&
              success;

    const Eigen::VectorXd exported = first.variance_.template cast<double>();
    harness.prior_variances_.assign(exported.data(),
                                    exported.data() + exported.size());
    harness.fixed_variance_ = true;
    harness.estimate_fixed_effects_ = false;
    harness.output_prefix_ = work + "/scenario_d_carry";
    const reml_analysis::Result<Scalar> second =
        reml_analysis::run(make_input(harness));

    success = expect_close(second.variance_, exported, tolerance,
                           "D second run did not keep the exported variance") &&
              success;
    success = check(harness.method_ == 2,
                    "D second run did not carry method 2 forward") &&
              success;
    const DenseModel second_model =
        build_dense_model(components, full, covariates, phenotype, exported);
    success = expect_close(harness.inverse_v_, second_model.inverse_v_, tolerance,
                           "D second run inverse V") &&
              success;
    success = expect_close(harness.projection_, second_model.projection_, tolerance,
                           "D second run projection") &&
              success;
    success = check(!file_exists(harness.output_prefix_ + ".hsq"),
                    "D second association run wrote a report") &&
              success;
    return success;
}

template <typename Scalar>
bool test_sticky_information_flag(const std::string& work) {
    const int sample_count = 20;
    const std::vector<Eigen::MatrixXd> components =
        univariate_components(sample_count);
    const std::vector<int> full = {0, 2, 4};
    const Eigen::MatrixXd covariates = univariate_covariates(sample_count);
    const Eigen::VectorXd phenotype = univariate_phenotype(sample_count);
    const Eigen::VectorXd priors =
        (Eigen::VectorXd(3) << 0.80, 0.25, 0.70).finished();
    const double tolerance = tolerance_for<Scalar>();

    const DenseModel initial_model =
        build_dense_model(components, full, covariates, phenotype, priors);
    const AiStep step = average_information_step(
        initial_model, components, full, priors, sample_count, 1000.0);
    Eigen::LLT<Eigen::MatrixXd> step_decomposition(step.information_);
    if (!check(step_decomposition.info() == Eigen::Success,
               "E one-step AI information is not positive definite")) {
        return false;
    }

    const SummaryOracle summary =
        build_summary_oracle(step.variance_, step.information_,
                             univariate_layout(3));
    Eigen::VectorXd standard_errors(3);
    for (int i = 0; i < 3; i++) {
        standard_errors[i] = std::sqrt(step.information_(i, i));
    }
    Eigen::VectorXd hsq_estimate(2);
    Eigen::VectorXd hsq_standard_error(2);
    for (int i = 0; i < 2; i++) {
        hsq_estimate[i] = summary.hsq_estimate_[i];
        hsq_standard_error[i] = std::sqrt(summary.hsq_variance_[i]);
    }
    const double sum_estimate =
        (step.variance_[0] + step.variance_[1]) / summary.vp1_estimate_;
    const double sum_variance = sum_heritability_variance(
        step.variance_, step.information_, summary);
    const std::string expected_report = format_univariate_report(
        {"V(G1)", "V(G2)", "V(e)"}, step.variance_, standard_errors,
        summary.vp1_estimate_, std::sqrt(summary.vp1_variance_),
        {"V(G1)/Vp", "V(G2)/Vp"}, hsq_estimate, hsq_standard_error, true,
        sum_estimate, std::sqrt(sum_variance), false, Eigen::VectorXd(),
        Eigen::VectorXd(), initial_model.log_likelihood_, false, 0.0, 0.0, 0, 0.0,
        sample_count);

    Harness<Scalar> harness;
    harness.components_ = cast_dense<Scalar>(components);
    harness.component_indices_ = full;
    harness.covariates_ = covariates.cast<Scalar>();
    harness.phenotype_ = phenotype.cast<Scalar>();
    harness.variable_names_ = {"V(G1)", "V(G2)", "V(e)", "unused3", "unused4"};
    harness.heritability_names_ = {"V(G1)/Vp", "V(G2)/Vp"};
    harness.sample_count_ = sample_count;
    harness.prior_variances_ = {0.80, 0.25, 0.70};
    harness.max_iterations_ = 5;
    harness.method_ = 0;
    harness.force_converge_ = true;
    harness.information_not_invertible_ = true;
    harness.no_likelihood_ratio_test_ = true;
    harness.inversion_ = reml_inversion::Policy{0, 0, 0.01};
    harness.trait1_ = reml_report::CaseControl{false, 0.0, -1.0};
    harness.trait2_ = reml_report::CaseControl{false, 0.0, -1.0};
    fill_identifiers(harness);
    harness.output_prefix_ = work + "/scenario_e";

    std::string console;
    reml_analysis::Result<Scalar> result;
    {
        CoutCapture capture;
        result = reml_analysis::run(make_input(harness));
        console = capture.str();
    }

    bool success = true;
    success = expect_close(result.variance_, step.variance_, tolerance,
                           "E one-step AI variance") &&
              success;
    success = check(harness.method_ == 0, "E one-step AI changed method") && success;
    success = check(harness.information_not_invertible_,
                    "E cleared the sticky information flag") &&
              success;
    success = check(console.find(
                        "Sampling variance/covariance of the estimates of variance components:") == std::string::npos,
                    "E printed the sampling section") &&
              success;
    success = check(console.find("Summary result of REML analysis:") != std::string::npos,
                    "E did not print the summary") &&
              success;
    if constexpr (std::is_same<Scalar, double>::value) {
        success = check_file(harness.output_prefix_ + ".hsq", expected_report,
                             "E .hsq") &&
                  success;
    }
    return success;
}

template <typename Scalar>
bool test_within_family_sparse(const std::string& work) {
    const int sample_count = 20;
    const SparseD sparse_component = tridiagonal_component(sample_count);
    const SparseD sparse_residual = identity_component(sample_count);
    const std::vector<SparseD> sparse = {sparse_component, sparse_residual};
    const std::vector<Eigen::MatrixXd> expanded = {dense_of(sparse_component),
                                                   dense_of(sparse_residual)};
    const std::vector<int> full = {0, 1};
    const Eigen::MatrixXd covariates = univariate_covariates(sample_count);
    const Eigen::VectorXd phenotype = univariate_phenotype(sample_count);
    const Eigen::VectorXd priors =
        (Eigen::VectorXd(2) << 0.90, 0.60).finished();
    const double tolerance = tolerance_for<Scalar>();

    const DenseModel model =
        build_dense_model(expanded, full, covariates, phenotype, priors);
    const Eigen::MatrixXd fisher =
        fisher_information(model.projection_, expanded, full);
    Eigen::LLT<Eigen::MatrixXd> fisher_decomposition(fisher);
    if (!check(fisher_decomposition.info() == Eigen::Success,
               "F Fisher information is not positive definite")) {
        return false;
    }
    const Eigen::MatrixXd information = 2.0 * fisher_decomposition.solve(
                                                  Eigen::MatrixXd::Identity(2, 2));
    const Eigen::VectorXd fixed_effects = model.inverse_xt_vx_ * (model.inverse_vx_.transpose() * phenotype);
    Eigen::MatrixXd random_effects(sample_count, 2);
    for (int j = 0; j < 2; j++) {
        random_effects.col(j) = expanded[j] * model.py_ * priors[j];
    }

    const SummaryOracle summary =
        build_summary_oracle(priors, information, univariate_layout(2));
    Eigen::VectorXd standard_errors(2);
    for (int i = 0; i < 2; i++) {
        standard_errors[i] = std::sqrt(information(i, i));
    }
    Eigen::VectorXd hsq_estimate(1);
    Eigen::VectorXd hsq_standard_error(1);
    hsq_estimate[0] = summary.hsq_estimate_[0];
    hsq_standard_error[0] = std::sqrt(summary.hsq_variance_[0]);
    Eigen::VectorXd fixed_standard_errors(2);
    for (int i = 0; i < 2; i++) {
        fixed_standard_errors[i] = std::sqrt(model.inverse_xt_vx_(i, i));
    }
    const std::string expected_report = format_univariate_report(
        {"V(G)", "V(e)"}, priors, standard_errors, summary.vp1_estimate_,
        std::sqrt(summary.vp1_variance_), {"V(G)/Vp"}, hsq_estimate,
        hsq_standard_error, false, 0.0, 0.0, true, fixed_effects,
        fixed_standard_errors, model.log_likelihood_, false, 0.0, 0.0, 0, 0.0,
        sample_count);

    Harness<Scalar> harness;
    harness.component_indices_ = full;
    harness.components_sparse_ = cast_sparse<Scalar>(sparse);
    harness.covariates_ = covariates.cast<Scalar>();
    harness.phenotype_ = phenotype.cast<Scalar>();
    harness.variable_names_ = {"V(G)", "V(e)"};
    harness.heritability_names_ = {"V(G)/Vp"};
    harness.sample_count_ = sample_count;
    harness.prior_variances_ = {0.90, 0.60};
    harness.within_family_ = true;
    harness.max_iterations_ = 1;
    harness.method_ = 1;
    harness.fixed_variance_ = true;
    harness.inversion_ = reml_inversion::Policy{0, 0, 0.01};
    harness.phenotypic_variance_ = 1.25;
    harness.second_phenotypic_variance_ = 0.75;
    harness.predict_random_effects_ = true;
    harness.estimate_fixed_effects_ = true;
    harness.no_likelihood_ratio_test_ = true;
    harness.trait1_ = reml_report::CaseControl{false, 0.0, -1.0};
    harness.trait2_ = reml_report::CaseControl{false, 0.0, -1.0};
    fill_identifiers(harness);
    harness.output_prefix_ = work + "/scenario_f";

    const reml_analysis::Result<Scalar> result =
        reml_analysis::run(make_input(harness));

    bool success = true;
    success = check(harness.components_.empty(),
                    "F no longer starts with an empty dense component list") &&
              success;
    success = expect_close(result.variance_, priors, tolerance,
                           "F sparse fixed variance") &&
              success;
    success = expect_close(harness.inverse_v_, model.inverse_v_, tolerance,
                           "F sparse inverse V") &&
              success;
    success = expect_close(harness.projection_, model.projection_, tolerance,
                           "F sparse projection") &&
              success;
    success = expect_close(harness.fixed_effects_, fixed_effects, tolerance,
                           "F sparse fixed effects") &&
              success;
    success = check(harness.method_ == 1, "F within-family changed method") && success;
    if constexpr (std::is_same<Scalar, double>::value) {
        success = check_file(harness.output_prefix_ + ".hsq", expected_report,
                             "F .hsq") &&
                  success;
        const std::string expected_individual_file = format_individual_effects(
            harness.family_ids_, harness.individual_ids_, harness.keep_, model.py_,
            priors, random_effects);
        success = check_file(harness.output_prefix_ + ".indi.blp",
                             expected_individual_file, "F .indi.blp") &&
                  success;
    }
    return success;
}

struct BivariateFixture {
    int sample_count_ = 20;
    int trait1_count_ = 10;
    int trait2_count_ = 10;
    std::vector<Eigen::MatrixXd> components_;
    std::vector<int> full_indices_;
    Eigen::MatrixXd covariates_;
    Eigen::VectorXd phenotype_;
    std::vector<std::string> variable_names_;
    std::vector<std::string> heritability_names_;
    Eigen::VectorXd priors_;
    VarianceLayoutOracle layout_;
};

BivariateFixture make_bivariate_fixture() {
    BivariateFixture fixture;
    const int n1 = fixture.trait1_count_;
    const int n2 = fixture.trait2_count_;
    const int num_indi = fixture.sample_count_;
    const Eigen::MatrixXd relationship = ar1(num_indi, 0.30);
    std::vector<int> trait1_rows;
    std::vector<int> trait2_rows;
    for (int i = 0; i < n1; i++) trait1_rows.push_back(i);
    for (int i = 0; i < n2; i++) trait2_rows.push_back(5 + i);

    fixture.components_.assign(6, Eigen::MatrixXd::Zero(num_indi, num_indi));
    for (int i = 0; i < n1; i++) {
        for (int j = 0; j < n2; j++) {
            fixture.components_[0](i, j) = relationship(trait1_rows[i], trait1_rows[j]);
            fixture.components_[1](n1 + i, n1 + j) =
                relationship(trait2_rows[i], trait2_rows[j]);
            fixture.components_[2](n1 + i, j) =
                relationship(trait2_rows[i], trait1_rows[j]);
            fixture.components_[2](j, n1 + i) =
                relationship(trait1_rows[j], trait2_rows[i]);
            if (trait2_rows[i] == trait1_rows[j]) {
                fixture.components_[5](n1 + i, j) = 1.0;
                fixture.components_[5](j, n1 + i) = 1.0;
            }
        }
    }
    for (int i = 0; i < n1; i++) {
        fixture.components_[3](i, i) = 1.0;
        fixture.components_[4](n1 + i, n1 + i) = 1.0;
    }

    fixture.covariates_ = Eigen::MatrixXd::Zero(num_indi, 4);
    fixture.phenotype_ = Eigen::VectorXd::Zero(num_indi);
    for (int i = 0; i < n1; i++) {
        fixture.covariates_(i, 0) = 1.0;
        fixture.covariates_(i, 1) = std::cos(0.31 * i);
        fixture.phenotype_[i] = std::sin(0.9 * i) + 0.3 * std::cos(0.2 * i);
    }
    for (int j = 0; j < n2; j++) {
        fixture.covariates_(n1 + j, 2) = 1.0;
        fixture.covariates_(n1 + j, 3) = std::cos(0.31 * j);
        fixture.phenotype_[n1 + j] =
            std::cos(0.7 * j) + 0.2 * std::sin(0.4 * j);
    }
    fixture.full_indices_ = {0, 1, 2, 3, 4, 5};
    fixture.variable_names_ = {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12", "V(e)_tr1",
                               "V(e)_tr2", "C(e)_tr12"};
    fixture.heritability_names_ = {"V(G)/Vp_tr1", "V(G)/Vp_tr2"};
    fixture.priors_ =
        (Eigen::VectorXd(6) << 0.70, 0.60, 0.25, 0.50, 0.40, 0.20).finished();
    fixture.layout_.trait1_ = {0, 3};
    fixture.layout_.trait2_ = {1, 4};
    fixture.layout_.covariance_ = {2, 5};
    return fixture;
}

template <typename Scalar>
bool test_bivariate_fixed_correlation(const std::string& work) {
    const BivariateFixture fixture = make_bivariate_fixture();
    const int num_indi = fixture.sample_count_;
    const double tolerance = tolerance_for<Scalar>();
    const DenseModel full_model = build_dense_model(
        fixture.components_, fixture.full_indices_, fixture.covariates_,
        fixture.phenotype_, fixture.priors_);
    const Eigen::MatrixXd average = average_information(
        full_model.projection_, fixture.components_, fixture.full_indices_,
        full_model.py_);
    Eigen::LLT<Eigen::MatrixXd> average_decomposition(average);
    if (!check(average_decomposition.info() == Eigen::Success,
               "C average information is not positive definite")) {
        return false;
    }
    const Eigen::MatrixXd full_information = average_decomposition.solve(
        Eigen::MatrixXd::Identity(6, 6));

    const std::vector<int> reduced_indices = {0, 1, 3, 4, 5};
    Eigen::VectorXd reduced_variance(5);
    for (int i = 0; i < 5; i++) {
        reduced_variance[i] = std::fabs(fixture.priors_[reduced_indices[i]]);
    }
    const double fixed_value = 0.45;
    std::vector<Eigen::MatrixXd> fixed_components = fixture.components_;
    fixed_components[0] = fixture.components_[0] + fixture.components_[2] * (0.5 * fixed_value * std::sqrt(reduced_variance[1] / reduced_variance[0]));
    fixed_components[1] = fixture.components_[1] + fixture.components_[2] * (0.5 * fixed_value * std::sqrt(reduced_variance[0] / reduced_variance[1]));
    const DenseModel fixed_model = build_dense_model(
        fixed_components, reduced_indices, fixture.covariates_,
        fixture.phenotype_, reduced_variance);
    bool success = true;
    success = check((full_model.inverse_v_ - fixed_model.inverse_v_).norm() > 1e-3 * std::max(1.0, full_model.inverse_v_.norm()),
                    "C full and fixed-correlation inverse V cannot be distinguished") &&
              success;

    const double likelihood_ratio = std::max(
        0.0, 2.0 * (full_model.log_likelihood_ - fixed_model.log_likelihood_));
    const double p_value =
        0.5 * distributions::chi_square_upper(1.0, likelihood_ratio);

    const SummaryOracle summary =
        build_summary_oracle(fixture.priors_, full_information, fixture.layout_);
    Eigen::VectorXd standard_errors(6);
    for (int i = 0; i < 6; i++) {
        standard_errors[i] = std::sqrt(full_information(i, i));
    }
    std::vector<double> heritability_estimate;
    std::vector<double> heritability_standard_error;
    for (int i = 0; i < 1; i++) {
        const int trait1 = fixture.layout_.trait1_[i];
        const int trait2 = fixture.layout_.trait2_[i];
        heritability_estimate.push_back(summary.hsq_estimate_[trait1]);
        heritability_standard_error.push_back(
            std::sqrt(summary.hsq_variance_[trait1]));
        heritability_estimate.push_back(summary.hsq_estimate_[trait2]);
        heritability_standard_error.push_back(
            std::sqrt(summary.hsq_variance_[trait2]));
    }
    const Eigen::VectorXd fixed_effects = full_model.inverse_xt_vx_ * (full_model.inverse_vx_.transpose() * fixture.phenotype_);
    Eigen::VectorXd fixed_standard_errors(4);
    for (int i = 0; i < 4; i++) {
        fixed_standard_errors[i] = std::sqrt(full_model.inverse_xt_vx_(i, i));
    }
    const CorrelationOracle correlation = build_correlation_oracle(
        fixture.priors_, full_information, fixture.layout_);
    const std::vector<double> fixed_values = {fixed_value};
    const std::string expected_report = format_bivariate_report(
        fixture.variable_names_, fixture.priors_, standard_errors,
        summary.vp1_estimate_, std::sqrt(summary.vp1_variance_),
        summary.vp2_estimate_, std::sqrt(summary.vp2_variance_),
        fixture.heritability_names_, heritability_estimate,
        heritability_standard_error, correlation, full_model.log_likelihood_, true,
        fixed_model.log_likelihood_, fixed_values, likelihood_ratio, p_value, num_indi, true,
        fixed_effects, fixed_standard_errors);

    Eigen::MatrixXd u_full(num_indi, 6);
    for (int j = 0; j < 6; j++) {
        u_full.col(j) = fixture.components_[j] * full_model.py_ * fixture.priors_[j];
    }

    std::vector<SparseD> sparse_components;
    for (const Eigen::MatrixXd& component : fixture.components_) {
        sparse_components.push_back(to_sparse(component));
    }

    Harness<Scalar> harness;
    harness.components_sparse_ = cast_sparse<Scalar>(sparse_components);
    harness.component_indices_ = fixture.full_indices_;
    harness.covariates_ = fixture.covariates_.cast<Scalar>();
    harness.phenotype_ = fixture.phenotype_.cast<Scalar>();
    harness.variable_names_ = fixture.variable_names_;
    harness.heritability_names_ = fixture.heritability_names_;
    harness.sample_count_ = num_indi;
    harness.prior_variances_.assign(fixture.priors_.data(),
                                    fixture.priors_.data() + fixture.priors_.size());
    harness.bivariate_ = true;
    harness.layout_ = {fixture.layout_.trait1_, fixture.layout_.trait2_,
                       fixture.layout_.covariance_};
    harness.fixed_correlation_values_ = {0.45, 0.60};
    harness.max_iterations_ = 1;
    harness.method_ = 0;
    harness.fixed_variance_ = true;
    harness.inversion_ = reml_inversion::Policy{0, 0, 0.01};
    harness.phenotypic_variance_ = 1.25;
    harness.second_phenotypic_variance_ = 0.75;
    harness.predict_random_effects_ = true;
    harness.estimate_fixed_effects_ = true;
    harness.no_likelihood_ratio_test_ = true;
    harness.trait1_ = reml_report::CaseControl{false, 0.0, -1.0};
    harness.trait2_ = reml_report::CaseControl{false, 0.0, -1.0};
    fill_identifiers(harness);
    harness.output_prefix_ = work + "/scenario_c";

    const reml_analysis::Result<Scalar> result =
        reml_analysis::run(make_input(harness));

    success = check(harness.components_.empty(),
                    "C bivariate run needed the dense component list") &&
              success;
    success = check(harness.phenotypic_variance_ == 1.25,
                    "C bivariate run recomputed the phenotypic variance") &&
              success;
    success = check(harness.second_phenotypic_variance_ == 0.75,
                    "C bivariate run changed the second phenotypic variance") &&
              success;
    success = expect_close(result.variance_, fixture.priors_, tolerance,
                           "C returned full variance") &&
              success;
    success = expect_close(harness.inverse_v_, fixed_model.inverse_v_, tolerance,
                           "C final inverse V is not the fixed-correlation state") &&
              success;
    success = expect_close(harness.projection_, fixed_model.projection_, tolerance,
                           "C final projection is not the fixed-correlation state") &&
              success;
    success = expect_close(harness.fixed_effects_, fixed_effects, tolerance,
                           "C full fixed effects") &&
              success;
    success = check(harness.method_ == 2,
                    "C fixed-correlation run did not leave method 2") &&
              success;
    success = check(harness.fixed_correlation_values_.size() == 1 && std::fabs(harness.fixed_correlation_values_[0] - 0.45) < 1e-12,
                    "C did not truncate the excess fixed values") &&
              success;
    success = check(harness.previous_layout_ == harness.layout_,
                    "C changed the full bivariate layout") &&
              success;

    for (int i = 0; i < 6; i++) {
        const Eigen::MatrixXd actual =
            dense_sparse<Scalar>(harness.components_sparse_[i]);
        const Eigen::MatrixXd expected = i < 2 ? fixed_components[i]
                                               : fixture.components_[i];
        success = expect_close(actual, expected, tolerance,
                               "C live sparse component") &&
                  success;
        const Eigen::MatrixXd snapshot =
            dense_sparse<Scalar>(harness.original_components_sparse_[i]);
        success = expect_close(snapshot, fixture.components_[i], tolerance,
                               "C original sparse snapshot") &&
                  success;
    }

    if constexpr (std::is_same<Scalar, double>::value) {
        success = check_file(harness.output_prefix_ + ".hsq", expected_report,
                             "C .hsq") &&
                  success;
        const std::string expected_individual_file = format_individual_effects(
            harness.family_ids_, harness.individual_ids_, harness.keep_,
            full_model.py_, fixture.priors_, u_full);
        success = check_file(harness.output_prefix_ + ".indi.blp",
                             expected_individual_file, "C .indi.blp") &&
                  success;
    }
    return success;
}

} // namespace

int main() {
    const std::string work = make_work_directory();
    bool success = true;
    success = test_dense_full_and_reduced<float>(work, false) && success;
    success = test_dense_full_and_reduced<double>(work, false) && success;
    success = test_dense_full_and_reduced<float>(work, true) && success;
    success = test_dense_full_and_reduced<double>(work, true) && success;
    success = test_association_only<float>(work) && success;
    success = test_association_only<double>(work) && success;
    success = test_sticky_information_flag<float>(work) && success;
    success = test_sticky_information_flag<double>(work) && success;
    success = test_within_family_sparse<float>(work) && success;
    success = test_within_family_sparse<double>(work) && success;
    success = test_bivariate_fixed_correlation<float>(work) && success;
    success = test_bivariate_fixed_correlation<double>(work) && success;
    if (success) std::filesystem::remove_all(work);
    if (!success) {
        std::cerr << "analysis.reml_analysis failed" << std::endl;
        return 1;
    }
    std::cout << "analysis.reml_analysis passed" << std::endl;
    return 0;
}
