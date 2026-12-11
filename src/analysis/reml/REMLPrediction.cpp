#include "infra/numeric_backend.h"

#include "analysis/reml/REMLPrediction.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <fstream>
#include <iomanip>
#include <ostream>
#include <string>
#include <vector>

template <typename Scalar>
reml_prediction::Matrix<Scalar> reml_prediction::random_effects(
    const std::vector<Matrix<Scalar>>& components,
    const std::vector<int>& component_indices, const Vector<Scalar>& py,
    const Vector<Scalar>& variance) {
    Matrix<Scalar> result(py.size(), static_cast<int>(component_indices.size()));
    for (std::size_t i = 0; i < component_indices.size(); i++) {
        result.col(i) =
            (components[component_indices[i]] * py) * variance[i];
    }
    return result;
}

template <typename Scalar>
reml_prediction::Matrix<Scalar> reml_prediction::random_effects(
    const Components<Scalar>& components,
    const std::vector<int>& component_indices, const Vector<Scalar>& py,
    const Vector<Scalar>& variance) {
    Matrix<Scalar> result(py.size(), static_cast<int>(component_indices.size()));
    for (std::size_t i = 0; i < component_indices.size(); i++) {
        result.col(i) =
            (components[component_indices[i]] * py) * variance[i];
    }
    return result;
}

template <typename Scalar>
reml_prediction::Vector<Scalar> reml_prediction::fixed_effects(
    const Matrix<Scalar>& inverse_xt_vx, const Matrix<Scalar>& inverse_vx,
    const Vector<Scalar>& phenotype) {
    return inverse_xt_vx * (inverse_vx.transpose() * phenotype);
}

template <typename Scalar>
reml_prediction::CrossValidatedBlup<Scalar>
reml_prediction::cross_validated_blup(
    const std::vector<Matrix<Scalar>>& components,
    const std::vector<int>& component_indices, const Matrix<Scalar>& inverse_v,
    const Matrix<Scalar>& inverse_vx, const Matrix<Scalar>& inverse_xt_vx,
    const Matrix<Scalar>& covariates, const Vector<Scalar>& phenotype,
    const Vector<Scalar>& variance) {
    CrossValidatedBlup<Scalar> result;
    Matrix<Scalar> xt = inverse_xt_vx * inverse_vx.transpose();
    result.fixed_effects_ = xt * phenotype;

    Matrix<Scalar> x_projection = covariates * xt;
    Vector<Scalar> projection_diagonal = x_projection.diagonal();
    Vector<Scalar> fixed_effect_prediction = x_projection * phenotype;
    Vector<Scalar> leave_one_out_prediction =
        (fixed_effect_prediction - projection_diagonal.cwiseProduct(phenotype)).array() /
        (1.0 - projection_diagonal.array()).array();
    Vector<Scalar> residual = phenotype - leave_one_out_prediction;
    Vector<Scalar> centered_residual = residual.array() - residual.mean();
    Vector<Scalar> base = inverse_v * centered_residual;

    const auto component_count = static_cast<int>(component_indices.size());
    const auto sample_count = static_cast<int>(phenotype.size());
    result.b_blups_.resize(sample_count, component_count);
    result.cv_blups_.resize(sample_count, component_count);
    for (int i = 0; i < component_count; i++) {
        result.b_blups_.col(i) = base * variance[i];
        Vector<Scalar> blup =
            components[component_indices[i]] * result.b_blups_.col(i);
        Vector<Scalar> diagonal(sample_count);
        for (int j = 0; j < sample_count; j++) {
            diagonal[j] = (components[component_indices[i]].col(j).array() *
                           inverse_v.col(j).array())
                              .sum() *
                          variance[i];
        }
        result.cv_blups_.col(i) =
            (blup.array() - diagonal.array() * centered_residual.array()).array() /
            (1.0 - diagonal.array()).array();
    }
    return result;
}

template <typename Scalar>
void reml_prediction::write_individual_effects(
    const std::string& filename, const std::vector<std::string>& fid,
    const std::vector<std::string>& pid, const std::vector<int>& keep,
    const Vector<Scalar>& py, const Vector<Scalar>& variance,
    const Matrix<Scalar>& blup_values) {
    std::ofstream output(filename.c_str());
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    for (std::size_t i = 0; i < keep.size(); i++) {
        output << fid[keep[i]] << "\t" << pid[keep[i]] << "\t";
        for (Eigen::Index j = 0; j < variance.size(); j++) {
            output << std::setprecision(6) << py[i] * variance[j] << "\t"
                   << blup_values(i, j) << "\t";
        }
        output << std::endl;
    }
    LOGGER << "\nBLUP solutions of the genetic effects for " << keep.size()
           << " individuals have been saved in the file [" << filename << "]."
           << std::endl;
}

template <typename Scalar>
void reml_prediction::write_cross_validated_effects(
    std::ofstream& output, const std::string& filename,
    const std::vector<std::string>& fid, const std::vector<std::string>& pid,
    const std::vector<int>& keep, const Matrix<Scalar>& b_blups,
    const Matrix<Scalar>& cv_blups) {
    for (std::size_t i = 0; i < keep.size(); i++) {
        output << fid[keep[i]] << "\t" << pid[keep[i]] << "\t";
        for (int j = 0; j < b_blups.cols(); j++) {
            output << std::setprecision(6) << b_blups(i, j) << "\t"
                   << cv_blups(i, j) << "\t";
        }
        output << std::endl;
    }
    LOGGER << "\ncvBLUP solutions of the genetic effects for " << keep.size()
           << " individuals have been saved in the file [" << filename << "]."
           << std::endl;
}

template reml_prediction::Matrix<float> reml_prediction::random_effects<float>(
    const std::vector<Matrix<float>>&, const std::vector<int>&,
    const Vector<float>&, const Vector<float>&);
template reml_prediction::Matrix<double> reml_prediction::random_effects<double>(
    const std::vector<Matrix<double>>&, const std::vector<int>&,
    const Vector<double>&, const Vector<double>&);

template reml_prediction::Matrix<float> reml_prediction::random_effects<float>(
    const Components<float>&, const std::vector<int>&,
    const Vector<float>&, const Vector<float>&);
template reml_prediction::Matrix<double> reml_prediction::random_effects<double>(
    const Components<double>&, const std::vector<int>&,
    const Vector<double>&, const Vector<double>&);

template reml_prediction::Vector<float> reml_prediction::fixed_effects<float>(
    const Matrix<float>&, const Matrix<float>&, const Vector<float>&);
template reml_prediction::Vector<double> reml_prediction::fixed_effects<double>(
    const Matrix<double>&, const Matrix<double>&, const Vector<double>&);

template reml_prediction::CrossValidatedBlup<float>
reml_prediction::cross_validated_blup<float>(
    const std::vector<Matrix<float>>&, const std::vector<int>&,
    const Matrix<float>&, const Matrix<float>&, const Matrix<float>&,
    const Matrix<float>&, const Vector<float>&, const Vector<float>&);
template reml_prediction::CrossValidatedBlup<double>
reml_prediction::cross_validated_blup<double>(
    const std::vector<Matrix<double>>&, const std::vector<int>&,
    const Matrix<double>&, const Matrix<double>&, const Matrix<double>&,
    const Matrix<double>&, const Vector<double>&, const Vector<double>&);

template void reml_prediction::write_individual_effects<float>(
    const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Vector<float>&, const Vector<float>&, const Matrix<float>&);
template void reml_prediction::write_individual_effects<double>(
    const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Vector<double>&, const Vector<double>&, const Matrix<double>&);

template void reml_prediction::write_cross_validated_effects<float>(
    std::ofstream&, const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Matrix<float>&, const Matrix<float>&);
template void reml_prediction::write_cross_validated_effects<double>(
    std::ofstream&, const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Matrix<double>&, const Matrix<double>&);
