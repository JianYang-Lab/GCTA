// Check the batched CG against a dense FP64 solve, that columns converging
// early leave the operator product while their solutions stay frozen, and that
// nonpositive or nonfinite curvature and the iteration budget fail loudly. A
// context-free operator must reject negative thread counts at the public
// context-aware entry and ignore a valid context.
#include "linalg/BatchCG.h"
#include "linalg/CovariateProjector.h"
#include "linalg/Projected.hpp"
#include "linalg/Shifted.hpp"
#include "linalg/SymmetricOperator.hpp"
#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

/// Dense SPD operator whose spectrum the test controls.
template <typename Scalar>
struct DenseOperator : gcta_linalg::SymmetricOperator<Scalar> {
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    Matrix matrix_;

    Eigen::Index size() const override {
        return matrix_.rows();
    }

  private:
    Matrix apply_matrix(const Matrix& rhs) const override {
        return matrix_ * rhs;
    }
};

/// Diagonal SPD operator: the elementwise products cannot cancel, so every
/// curvature dot product stays positive and only the convergence rate can fail.
template <typename Scalar>
struct DiagonalOperator : gcta_linalg::SymmetricOperator<Scalar> {
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> diagonal_;

    Eigen::Index size() const override {
        return diagonal_.size();
    }

  private:
    Matrix apply_matrix(const Matrix& rhs) const override {
        return diagonal_.asDiagonal() * rhs;
    }
};

/// Identity-scaled 1x1 operator whose product on call @p injected_call returns a
/// stale zero instead of the exact multiple. With a zero initial guess the first
/// update already solves the system, so the verification at call 3 would confirm
/// convergence; the stale zero makes the solver believe the residual is the full
/// right-hand side and forces the restart-from-direct-residual branch that float
/// rounding otherwise triggers only by chance.
template <typename Scalar>
struct RestartForcingOperator : gcta_linalg::SymmetricOperator<Scalar> {
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    RestartForcingOperator(Scalar diagonal, Eigen::Index injected_call) : diagonal_(diagonal), injected_call_(injected_call) {
    }

    mutable Eigen::Index calls_ = 0;

    Eigen::Index size() const override {
        return 1;
    }

  private:
    Matrix apply_matrix(const Matrix& rhs) const override {
        ++calls_;
        if (calls_ == injected_call_) return Matrix::Zero(rhs.rows(), rhs.cols());
        return diagonal_ * rhs;
    }

    Scalar diagonal_;
    Eigen::Index injected_call_;
};

/// Record the column count of every operator product.
template <typename Scalar>
struct CountingOperator : gcta_linalg::SymmetricOperator<Scalar> {
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    const gcta_linalg::SymmetricOperator<Scalar>& inner_;
    mutable std::vector<Eigen::Index> widths_;

    explicit CountingOperator(const gcta_linalg::SymmetricOperator<Scalar>& inner) : inner_(inner) {
    }
    Eigen::Index size() const override {
        return inner_.size();
    }

  private:
    Matrix apply_matrix(const Matrix& rhs) const override {
        widths_.push_back(rhs.cols());
        return inner_.apply(rhs);
    }
};

} // namespace

int main() {
    constexpr int NUM_SAMPLES = 300;
    constexpr int COLUMNS = 40;
    constexpr int EASY = COLUMNS / 2;
    // Condition 100. The left half of the right-hand sides are eigenvectors of the largest
    // eigenvalues and converge long before the random right half.
    const Eigen::MatrixXd noise = Eigen::MatrixXd::Random(NUM_SAMPLES, NUM_SAMPLES);
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> decomposition(noise + noise.transpose());
    Eigen::VectorXd eigenvalues(NUM_SAMPLES);
    for (int idx = 0; idx < NUM_SAMPLES; ++idx) {
        eigenvalues(idx) = std::pow(10.0, -1.0 + 2.0 * idx / (NUM_SAMPLES - 1));
    }
    const Eigen::MatrixXd dense =
        decomposition.eigenvectors() * eigenvalues.asDiagonal() * decomposition.eigenvectors().transpose();
    DenseOperator<float> op;
    op.matrix_ = dense.cast<float>();
    Eigen::MatrixXd rhs = Eigen::MatrixXd::Random(NUM_SAMPLES, COLUMNS);
    rhs.leftCols(EASY) = decomposition.eigenvectors().rightCols(EASY);
    const Eigen::MatrixXd expected = dense.llt().solve(rhs);

    CountingOperator<float> counted(op);
    // The right-hand side is an expression, which the solver evaluates once.
    const Eigen::MatrixXf solution = gcta_linalg::BatchCG::solve(counted, rhs.cast<float>());
    // The solver certifies a 1e-5 relative residual, which bounds the error by the condition
    // number times that residual.
    constexpr double ERROR_TOLERANCE = 1e-3;
    const Eigen::MatrixXd error = (solution.cast<double>() - expected).cwiseAbs().colwise().maxCoeff().array() /
                                  expected.cwiseAbs().colwise().maxCoeff().array().max(1e-300);
    if (!(error.maxCoeff() < ERROR_TOLERANCE)) {
        std::cerr << "maximum relative error=" << error.maxCoeff() << '\n';
        return 1;
    }

    // Early-converging columns leave the batch, so some product is narrower than the block,
    // while the closing product is the full-block residual verification.
    const Eigen::Index narrowest = *std::min_element(counted.widths_.begin(), counted.widths_.end());
    const Eigen::Index products = std::accumulate(counted.widths_.begin(), counted.widths_.end(), Eigen::Index{0});
    if (!(narrowest < COLUMNS) || counted.widths_.back() != COLUMNS ||
        !(products < Eigen::Index(counted.widths_.size()) * COLUMNS)) {
        std::cerr << "product widths:";
        for (Eigen::Index width : counted.widths_) std::cerr << ' ' << width;
        std::cerr << '\n';
        return 2;
    }

    // A warm start at the reference solution still has a residual above the recursive
    // tolerance because the FP64 solution is rounded to float, but it needs far fewer
    // products than starting from the right-hand side itself.
    CountingOperator<float> exact_count(op);
    const Eigen::MatrixXf exact = expected.cast<float>();
    const Eigen::MatrixXf warm = gcta_linalg::BatchCG::solve(exact_count, rhs.cast<float>(), &exact);
    if (!(exact_count.widths_.size() < counted.widths_.size())) {
        std::cerr << "exact warm start used " << exact_count.widths_.size() << " products, cold used "
                  << counted.widths_.size() << '\n';
        return 4;
    }
    const Eigen::MatrixXd warm_error = (warm.cast<double>() - expected).cwiseAbs().colwise().maxCoeff().array() /
                                       expected.cwiseAbs().colwise().maxCoeff().array().max(1e-300);
    if (!(warm_error.maxCoeff() < ERROR_TOLERANCE)) {
        std::cerr << "warm maximum relative error=" << warm_error.maxCoeff() << '\n';
        return 4;
    }

    // A perturbed exact solution is still a better start than the right-hand side itself.
    const Eigen::MatrixXf perturbed = 0.9f * exact;
    CountingOperator<float> perturbed_count(op);
    const Eigen::MatrixXf warm_perturbed = gcta_linalg::BatchCG::solve(perturbed_count, rhs.cast<float>(), &perturbed);
    const Eigen::MatrixXd perturbed_error = (warm_perturbed.cast<double>() - expected).cwiseAbs().colwise().maxCoeff().array() /
                                            expected.cwiseAbs().colwise().maxCoeff().array().max(1e-300);
    if (!(perturbed_error.maxCoeff() < ERROR_TOLERANCE) ||
        perturbed_count.widths_.size() > counted.widths_.size()) {
        std::cerr << "perturbed warm start: products=" << perturbed_count.widths_.size()
                  << " cold=" << counted.widths_.size() << " error=" << perturbed_error.maxCoeff() << '\n';
        return 4;
    }

    // The double pipeline narrows the batched product the same way: for the same
    // system, the left eigenvector columns of rhs converge after one update while
    // the random columns keep iterating, so the solver products only the active
    // columns through the IndexedView path of the operator interface.
    DenseOperator<double> op_double;
    op_double.matrix_ = dense;
    CountingOperator<double> counted_double(op_double);
    const Eigen::MatrixXd active_solution = gcta_linalg::BatchCG::solve(counted_double, rhs);
    const Eigen::MatrixXd active_error = (active_solution - expected).cwiseAbs().colwise().maxCoeff().array() /
                                         expected.cwiseAbs().colwise().maxCoeff().array().max(1e-300);
    if (!(active_error.maxCoeff() < ERROR_TOLERANCE)) {
        std::cerr << "double active-column maximum relative error=" << active_error.maxCoeff() << '\n';
        return 8;
    }
    const Eigen::Index narrowest_double = *std::min_element(counted_double.widths_.begin(), counted_double.widths_.end());
    const Eigen::Index products_double = std::accumulate(counted_double.widths_.begin(), counted_double.widths_.end(), Eigen::Index{0});
    if (!(narrowest_double < COLUMNS) || counted_double.widths_.back() != COLUMNS ||
        !(products_double < Eigen::Index(counted_double.widths_.size()) * COLUMNS)) {
        std::cerr << "double product widths:";
        for (Eigen::Index width : counted_double.widths_) std::cerr << ' ' << width;
        std::cerr << '\n';
        return 9;
    }

    // The recursive residual can drift below the direct one; the solver must detect
    // that at the direct verification and restart from the direct residual instead
    // of returning early. The mock makes the drift deterministic: every product is
    // exact except call 3, the first direct verification, which returns a stale
    // zero product. With the zero initial guess the iterate already solves the 1x1
    // system after the first update, so the poisoned verification wrongly restarts
    // from the full right-hand side, one overshooting update follows, and the
    // second direct verification recovers. The clean solve of the same system
    // converges at call 3, so the call counts prove the branch really ran.
    Eigen::MatrixXd restart_rhs(1, 1);
    restart_rhs(0, 0) = 2.0;
    const Eigen::MatrixXd zero_guess = Eigen::MatrixXd::Zero(1, 1);
    RestartForcingOperator<double> clean(0.5, 0);
    const Eigen::MatrixXd clean_solution = gcta_linalg::BatchCG::solve(clean, restart_rhs, &zero_guess);
    if (clean.calls_ != 3 || clean_solution(0, 0) != 4.0) {
        std::cerr << "clean 1x1 solve: calls=" << clean.calls_ << " solution=" << clean_solution(0, 0) << '\n';
        return 7;
    }
    RestartForcingOperator<double> poisoned(0.5, 3);
    const Eigen::MatrixXd restarted_solution =
        gcta_linalg::BatchCG::solve(poisoned, restart_rhs, &zero_guess);
    // Trace: call 1 computes r0 = rhs; call 2 is the update product, after which the
    // exact solution 4 = 2*rhs is reached with a zero recursive residual; call 3 is
    // the poisoned verification, so the solver restarts with r = rhs and overshoots
    // to 4*rhs at call 4; call 5 verifies that overshoot and restarts again; the
    // recovery product at call 6 returns to 2*rhs and call 7 verifies convergence.
    if (poisoned.calls_ != 7 || restarted_solution(0, 0) != 4.0) {
        std::cerr << "restarted 1x1 solve: calls=" << poisoned.calls_
                  << " solution=" << restarted_solution(0, 0) << '\n';
        return 7;
    }

    // The double pipeline: a dense double operator through Projected, Shifted and BatchCG
    // must agree with the dense solve of the matrix they stand for.
    constexpr int DIM = 120;
    constexpr int COVARIATES = 5;
    const Eigen::MatrixXd factors = Eigen::MatrixXd::Random(DIM, DIM);
    const Eigen::MatrixXd symmetric = factors * factors.transpose() / DIM + Eigen::MatrixXd::Identity(DIM, DIM);
    DenseOperator<double> dense_double;
    dense_double.matrix_ = symmetric;
    const Eigen::HouseholderQR<Eigen::MatrixXd> basis_qr(Eigen::MatrixXd::Random(DIM, COVARIATES));
    const Eigen::MatrixXd basis = basis_qr.householderQ() * Eigen::MatrixXd::Identity(DIM, COVARIATES);
    const Eigen::MatrixXd projection = Eigen::MatrixXd::Identity(DIM, DIM) - basis * basis.transpose();
    constexpr double SHIFT = 0.75;
    const Eigen::MatrixXd variance = projection * symmetric * projection + SHIFT * Eigen::MatrixXd::Identity(DIM, DIM);
    const Eigen::MatrixXd rhs_double = Eigen::MatrixXd::Random(DIM, 8);
    const Eigen::MatrixXd expected_double = variance.llt().solve(rhs_double);
    const gcta_linalg::CovariateProjector<double> projector_double(basis);
    const gcta_linalg::Projected<double> projected_double(dense_double, projector_double);
    const gcta_linalg::Shifted<double> shifted_double(projected_double, SHIFT);
    const Eigen::MatrixXd solution_double = gcta_linalg::BatchCG::solve(shifted_double, rhs_double);
    // Eigenvalues of the variance lie within [0.75, about 6], so the solver's 1e-5 relative
    // residual bounds the error below 1e-4.
    const Eigen::MatrixXd error_double = (solution_double - expected_double).cwiseAbs().colwise().maxCoeff().array() /
                                         expected_double.cwiseAbs().colwise().maxCoeff().array().max(1e-300);
    if (!(error_double.maxCoeff() < 1e-4)) {
        std::cerr << "double maximum relative error=" << error_double.maxCoeff() << '\n';
        return 3;
    }

    // Negative definite curvature of an active direction must be rejected, not iterated.
    DenseOperator<double> negative;
    negative.matrix_ = -Eigen::MatrixXd::Identity(3, 3);
    bool rejected = false;
    try {
        gcta_linalg::BatchCG::solve(negative, Eigen::MatrixXd::Random(3, 2));
    } catch (const gcta_linalg::IterativeSolveFailure&) {
        rejected = true;
    }
    if (!rejected) {
        std::cerr << "nonpositive curvature was not rejected\n";
        return 5;
    }

    // A curvature dot product overflowing the accumulation must be rejected as nonfinite.
    DenseOperator<double> huge;
    huge.matrix_ = Eigen::MatrixXd::Constant(2, 2, 1e300);
    rejected = false;
    try {
        gcta_linalg::BatchCG::solve(huge, Eigen::MatrixXd::Random(2, 1));
    } catch (const gcta_linalg::IterativeSolveFailure&) {
        rejected = true;
    }
    if (!rejected) {
        std::cerr << "nonfinite curvature was not rejected\n";
        return 5;
    }

    // An operator that only overrides the context-free hook still rejects a
    // negative thread count at the public context-aware entry.
    bool rejected_context = false;
    try {
        (void)op.apply(gcta_linalg::ExecutionContext{-1}, rhs.cast<float>());
    } catch (const std::invalid_argument&) {
        rejected_context = true;
    }
    if (!rejected_context) {
        std::cerr << "negative context threads were accepted by a context-free operator\n";
        return 10;
    }

    // A valid explicit context reaches the default hook of a context-free
    // operator and must return the same values as the context-free route,
    // for a matrix and for an expression right-hand side.
    const Eigen::MatrixXf contextual_expression = op.apply(gcta_linalg::ExecutionContext{2}, rhs.cast<float>());
    const Eigen::MatrixXf contextual_matrix =
        op.apply(gcta_linalg::ExecutionContext{}, Eigen::MatrixXf(rhs.cast<float>()));
    const Eigen::MatrixXf context_free = op.apply(rhs.cast<float>());
    if (contextual_expression != context_free || contextual_matrix != context_free) {
        std::cerr << "context-free operator returned different values under a context\n";
        return 11;
    }

    // The double instantiation of a context-free operator routes identically.
    const Eigen::MatrixXd contextual_expression_double =
        dense_double.apply(gcta_linalg::ExecutionContext{2}, rhs_double * 1.0);
    const Eigen::MatrixXd contextual_matrix_double =
        dense_double.apply(gcta_linalg::ExecutionContext{}, Eigen::MatrixXd(rhs_double));
    const Eigen::MatrixXd context_free_double = dense_double.apply(rhs_double);
    if (contextual_expression_double != context_free_double || contextual_matrix_double != context_free_double) {
        std::cerr << "context-free double operator returned different values under a context\n";
        return 12;
    }
    try {
        (void)dense_double.apply(gcta_linalg::ExecutionContext{-1}, rhs_double);
        std::cerr << "negative context threads were accepted by a context-free double operator\n";
        return 13;
    } catch (const std::invalid_argument&) {
    }
    try {
        (void)dense_double.apply(gcta_linalg::ExecutionContext{-1}, rhs_double * 1.0);
        std::cerr << "negative context threads were accepted by a context-free double operator\n";
        return 13;
    } catch (const std::invalid_argument&) {
    }

    // A double diagonal SPD system with more than 128 distinct eigenvalues and a
    // condition near 1e6 reduces the residual too slowly to satisfy the verified
    // tolerance within the update budget. Elementwise products keep every curvature
    // dot product positive, so the failure can only be the budget exhaustion; the
    // message check rejects a curvature failure masquerading as one.
    constexpr int BUDGET_DIM = 160;
    DiagonalOperator<double> budget;
    budget.diagonal_.resize(BUDGET_DIM);
    for (int idx = 0; idx < BUDGET_DIM; ++idx) {
        budget.diagonal_(idx) = std::pow(10.0, 6.0 * idx / (BUDGET_DIM - 1));
    }
    rejected = false;
    try {
        gcta_linalg::BatchCG::solve(budget, Eigen::MatrixXd::Random(BUDGET_DIM, 2));
    } catch (const gcta_linalg::IterativeSolveFailure& failure) {
        rejected = std::string(failure.what()) == "CG failed to satisfy residual tolerance";
    }
    if (!rejected) {
        std::cerr << "exhausting the iteration budget was not reported\n";
        return 6;
    }

    // The string overload lets a caller build the failure message dynamically;
    // the solver itself only throws the literal overload.
    const std::string dynamic_message = "CG failed with a dynamic message";
    if (std::string(gcta_linalg::IterativeSolveFailure(dynamic_message).what()) != dynamic_message) {
        std::cerr << "the string failure constructor did not keep its message\n";
        return 14;
    }
    return 0;
}
