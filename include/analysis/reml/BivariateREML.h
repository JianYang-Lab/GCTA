#pragma once

#include "analysis/grm/SparseComponents.h"

#include "linalg/ExecutionContext.hpp"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <string>
#include <utility>
#include <vector>

namespace bivariate_reml {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
template <typename Scalar>
using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
template <typename Scalar>
using Components = SparseComponentVector<Scalar>;

// Variance-component positions for one genetic or residual covariance:
// trait1_[k] and trait2_[k] are the two variances, covariance_[k] their
// covariance. There is one fewer genetic component than trait positions;
// the final trait positions are the residual variances.
struct CorrelationLayout {
    std::vector<int> trait1_;
    std::vector<int> trait2_;
    std::vector<int> covariance_;
};

// One sparse component's reserve capacity, split at n1: the first n1
// columns reserve the first count and the last n2 columns the second.
using ReserveCapacity = std::pair<int, int>;

// Sparse layout for G >= 1 genetic components: correlation positions,
// the selected component indices, and the reserve capacity of each
// component. There are 3G + 3 components, one fewer when the residual
// covariance is ignored.
struct ComponentPlan {
    int n1_ = 0;
    int n2_ = 0;
    CorrelationLayout correlation_;
    std::vector<int> component_indices_;
    std::vector<ReserveCapacity> reserve_;
};

// Builds the component plan for G >= 1 genetic components.
ComponentPlan make_component_plan(int genetic_component_count, int n1, int n2,
                                  bool ignore_ce);

// Resizes components to one n1+n2 square matrix per planned component,
// then reserves each component's per-column capacity in place.
template <typename Scalar>
void reserve_components(Components<Scalar>& components,
                        const ComponentPlan& plan);

// Fills the three sparse genetic blocks at pos, pos+1 and pos+2:
// G1(i,j) = grm(row_map[nms1[i]], column_map[nms1[j]]),
// G2(i+n1,j+n1) = grm(row_map[nms2[i]], column_map[nms2[j]]), and
// GC(i+n1,j) = grm(row_map[nms2[i]], column_map[nms1[j]]),
// GC(i,j+n1) = grm(row_map[nms1[i]], column_map[nms2[j]]).
// Every stored entry is inserted, including an explicit zero, and each
// block is finalized. The components must already be sized n1+n2 square.
template <typename Scalar>
void fill_genetic_components(const Matrix<Scalar>& grm,
                             const std::vector<int>& row_map,
                             const std::vector<int>& column_map,
                             const std::vector<int>& nms1,
                             const std::vector<int>& nms2,
                             int n1, int n2,
                             Components<Scalar>& components, int pos);

// Fills the two identity residual blocks at pos and pos+1, and unless
// ignore_ce the residual covariance at pos+2. The covariance has ones where
// nms2[i] == nms1[j] at (n1+i,j) and (i,n1+j), and is deliberately not
// finalized.
template <typename Scalar>
void fill_residual_components(const std::vector<int>& nms1,
                              const std::vector<int>& nms2,
                              int n1, int n2, bool ignore_ce,
                              Components<Scalar>& components, int pos);

// Stacks the fixed-effect design of the two traits: the first n1 rows hold
// design rows nms1 in the left half, the next n2 rows hold design rows nms2
// in the right half, and every other entry is zero. The output is
// Zero(n1 + n2, 2 * design.cols()); n1 and n2 are used as given rather than
// derived from the selection sizes, preserving the legacy record layout.
template <typename Scalar>
Matrix<Scalar> stack_design(const Matrix<Scalar>& design,
                            const std::vector<int>& nms1,
                            const std::vector<int>& nms2,
                            int n1, int n2);

// Bends each 2x2 variance-covariance matrix whose smallest eigenvalue is
// non-positive. The legacy note is emitted at most once per run; note_emitted
// carries the run state so repeated runs keep the same first note.
template <typename Scalar>
void constrain_correlation(Vector<Scalar>& varcmp,
                           const CorrelationLayout& layout,
                           bool ignore_residual_covariance,
                           double diagonal_scale,
                           bool& note_emitted);

// Computes genetic correlations and their variances from the genetic
// variance components and the information matrix.
template <typename Scalar>
void calculate_correlation(const Vector<Scalar>& varcmp,
                           const Matrix<Scalar>& information,
                           const CorrelationLayout& layout,
                           Vector<Scalar>& rg,
                           Vector<Scalar>& rg_variance,
                           std::vector<std::string>& rg_names);

// Rebuilds the two variance components of each fixed genetic correlation
// from the original components: each variance becomes its original value
// plus half the original covariance scaled by the fixed correlation and
// the trait variance ratio. reduced_layout selects those variances in the
// covariance-reduced model, original_layout the components to rebuild.
template <typename Scalar>
void update_fixed_correlation_components(
    const Vector<Scalar>& previous_variance,
    const CorrelationLayout& reduced_layout,
    const CorrelationLayout& original_layout,
    const std::vector<double>& fixed_correlation_values,
    const Components<Scalar>& original_components,
    Components<Scalar>& updated_components);

template <typename Scalar>
bool invert_v(const Components<Scalar>& sparse_components,
              const std::vector<int>& component_indices, int sample_count,
              const Vector<Scalar>& previous_variance,
              Matrix<Scalar>& inverse, double& logdet, int& method,
              const gcta_linalg::ExecutionContext& execution_context = gcta_linalg::ExecutionContext{});

extern template void fill_genetic_components<float>(
    const Matrix<float>&, const std::vector<int>&, const std::vector<int>&,
    const std::vector<int>&, const std::vector<int>&, int, int,
    Components<float>&, int);
extern template void fill_genetic_components<double>(
    const Matrix<double>&, const std::vector<int>&, const std::vector<int>&,
    const std::vector<int>&, const std::vector<int>&, int, int,
    Components<double>&, int);

extern template void fill_residual_components<float>(
    const std::vector<int>&, const std::vector<int>&, int, int, bool,
    Components<float>&, int);
extern template void fill_residual_components<double>(
    const std::vector<int>&, const std::vector<int>&, int, int, bool,
    Components<double>&, int);

extern template void reserve_components<float>(Components<float>&,
                                               const ComponentPlan&);
extern template void reserve_components<double>(Components<double>&,
                                                const ComponentPlan&);

extern template Matrix<float> stack_design<float>(
    const Matrix<float>&, const std::vector<int>&,
    const std::vector<int>&, int, int);
extern template Matrix<double> stack_design<double>(
    const Matrix<double>&, const std::vector<int>&,
    const std::vector<int>&, int, int);

extern template bool invert_v<float>(const Components<float>&,
                                     const std::vector<int>&, int, const Vector<float>&,
                                     Matrix<float>&, double&, int&, const gcta_linalg::ExecutionContext&);
extern template bool invert_v<double>(const Components<double>&,
                                      const std::vector<int>&, int, const Vector<double>&,
                                      Matrix<double>&, double&, int&, const gcta_linalg::ExecutionContext&);

extern template void update_fixed_correlation_components<float>(
    const Vector<float>&, const CorrelationLayout&,
    const CorrelationLayout&, const std::vector<double>&,
    const Components<float>&, Components<float>&);
extern template void update_fixed_correlation_components<double>(
    const Vector<double>&, const CorrelationLayout&,
    const CorrelationLayout&, const std::vector<double>&,
    const Components<double>&, Components<double>&);

extern template void constrain_correlation<float>(Vector<float>&,
                                                  const CorrelationLayout&, bool, double, bool&);
extern template void constrain_correlation<double>(Vector<double>&,
                                                   const CorrelationLayout&, bool, double, bool&);

extern template void calculate_correlation<float>(const Vector<float>&,
                                                  const Matrix<float>&, const CorrelationLayout&, Vector<float>&,
                                                  Vector<float>&, std::vector<std::string>&);
extern template void calculate_correlation<double>(const Vector<double>&,
                                                   const Matrix<double>&, const CorrelationLayout&, Vector<double>&,
                                                   Vector<double>&, std::vector<std::string>&);
} // namespace bivariate_reml
