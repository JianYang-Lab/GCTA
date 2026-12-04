#pragma once

#include "analysis/grm/SparseComponents.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <fstream>
#include <string>
#include <vector>

namespace reml_prediction {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
template <typename Scalar>
using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
template <typename Scalar>
using Components = SparseComponentVector<Scalar>;

// BLUP of each selected random effect: column i is
// (component[component_indices[i]] * py) * variance[i].
template <typename Scalar>
Matrix<Scalar> random_effects(const std::vector<Matrix<Scalar>>& components,
                              const std::vector<int>& component_indices,
                              const Vector<Scalar>& py,
                              const Vector<Scalar>& variance);

template <typename Scalar>
Matrix<Scalar> random_effects(const Components<Scalar>& components,
                              const std::vector<int>& component_indices,
                              const Vector<Scalar>& py,
                              const Vector<Scalar>& variance);

// Fixed-effect estimates: inverse_xt_vx * (inverse_vx.transpose() * phenotype).
template <typename Scalar>
Vector<Scalar> fixed_effects(const Matrix<Scalar>& inverse_xt_vx,
                             const Matrix<Scalar>& inverse_vx,
                             const Vector<Scalar>& phenotype);

template <typename Scalar>
struct CrossValidatedBlup {
    Vector<Scalar> fixed_effects_;
    Matrix<Scalar> b_blups_;
    Matrix<Scalar> cv_blups_;
};

// Leave-one-out predictions from the dense genetic relationship matrices.
// The design matrices must come from the same variance components as the
// component list; the caller recomputes them after the fit.
template <typename Scalar>
CrossValidatedBlup<Scalar> cross_validated_blup(
    const std::vector<Matrix<Scalar>>& components,
    const std::vector<int>& component_indices,
    const Matrix<Scalar>& inverse_v,
    const Matrix<Scalar>& inverse_vx,
    const Matrix<Scalar>& inverse_xt_vx,
    const Matrix<Scalar>& covariates,
    const Vector<Scalar>& phenotype,
    const Vector<Scalar>& variance);

// Writes the legacy .indi.blp layout: a headerless row per kept individual
// with both the BLUP, scaled by the individual's own py value, and the
// corresponding blup_values entry for every variance component.
template <typename Scalar>
void write_individual_effects(const std::string& filename,
                              const std::vector<std::string>& fid,
                              const std::vector<std::string>& pid,
                              const std::vector<int>& keep,
                              const Vector<Scalar>& py,
                              const Vector<Scalar>& variance,
                              const Matrix<Scalar>& blup_values);

// Writes the legacy .indi.cvblp layout: a headerless row per kept
// individual with both cross-validated BLUPs for every component.
template <typename Scalar>
void write_cross_validated_effects(std::ofstream& output,
                                   const std::string& filename,
                                   const std::vector<std::string>& fid,
                                   const std::vector<std::string>& pid,
                                   const std::vector<int>& keep,
                                   const Matrix<Scalar>& b_blups,
                                   const Matrix<Scalar>& cv_blups);

extern template Matrix<float> random_effects<float>(
    const std::vector<Matrix<float>>&, const std::vector<int>&,
    const Vector<float>&, const Vector<float>&);
extern template Matrix<double> random_effects<double>(
    const std::vector<Matrix<double>>&, const std::vector<int>&,
    const Vector<double>&, const Vector<double>&);

extern template Matrix<float> random_effects<float>(
    const Components<float>&, const std::vector<int>&,
    const Vector<float>&, const Vector<float>&);
extern template Matrix<double> random_effects<double>(
    const Components<double>&, const std::vector<int>&,
    const Vector<double>&, const Vector<double>&);

extern template Vector<float> fixed_effects<float>(
    const Matrix<float>&, const Matrix<float>&, const Vector<float>&);
extern template Vector<double> fixed_effects<double>(
    const Matrix<double>&, const Matrix<double>&, const Vector<double>&);

extern template CrossValidatedBlup<float> cross_validated_blup<float>(
    const std::vector<Matrix<float>>&, const std::vector<int>&,
    const Matrix<float>&, const Matrix<float>&, const Matrix<float>&,
    const Matrix<float>&, const Vector<float>&, const Vector<float>&);
extern template CrossValidatedBlup<double> cross_validated_blup<double>(
    const std::vector<Matrix<double>>&, const std::vector<int>&,
    const Matrix<double>&, const Matrix<double>&, const Matrix<double>&,
    const Matrix<double>&, const Vector<double>&, const Vector<double>&);

extern template void write_individual_effects<float>(
    const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Vector<float>&, const Vector<float>&, const Matrix<float>&);
extern template void write_individual_effects<double>(
    const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Vector<double>&, const Vector<double>&, const Matrix<double>&);

extern template void write_cross_validated_effects<float>(
    std::ofstream&, const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Matrix<float>&, const Matrix<float>&);
extern template void write_cross_validated_effects<double>(
    std::ofstream&, const std::string&, const std::vector<std::string>&,
    const std::vector<std::string>&, const std::vector<int>&,
    const Matrix<double>&, const Matrix<double>&);
} // namespace reml_prediction
