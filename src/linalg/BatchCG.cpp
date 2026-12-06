#include "linalg/BatchCG.h"

#include <cmath>
#include <vector>

namespace gcta_linalg {

// Batch only operator products; each column has an independent CG recurrence.
// Columns converge at different steps, so each iteration multiplies only the
// columns still iterating: a converged column skips its update anyway, and its
// product would be discarded. Its solution, residual and direction stay frozen
// until a restart.
template <typename Scalar>
Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> BatchCG::solve_matrix(
    const SymmetricOperator<Scalar>& op, const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& rhs,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>* initial_guess) {
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    constexpr int MAX_ITERATIONS = 128;
    constexpr double RECURSIVE_TOLERANCE_SQ = 1e-12;
    constexpr double TRUE_TOLERANCE_SQ = 1e-10;

    Matrix solution = initial_guess ? *initial_guess : Matrix(rhs);
    Matrix residual = rhs - op.apply(solution);
    Matrix direction = residual;
    const Eigen::VectorXd rhs_norm_sq = rhs.template cast<double>().colwise().squaredNorm();
    Eigen::VectorXd rho_columns = residual.template cast<double>().colwise().squaredNorm();
    std::vector<Eigen::Index> active;

    for (int iter = 0; iter <= MAX_ITERATIONS; ++iter) {
        if ((rho_columns.array() <= RECURSIVE_TOLERANCE_SQ * rhs_norm_sq.array()).all()) {
            // Verify convergence with a directly recomputed residual, not the recursive one.
            Matrix direct_residual = rhs - op.apply(solution);
            Eigen::VectorXd residual_norm_sq = direct_residual.template cast<double>().colwise().squaredNorm();
            if ((residual_norm_sq.array() <= TRUE_TOLERANCE_SQ * rhs_norm_sq.array()).all()) {
                return solution;
            }
            // Restart if recursive residuals drifted below the direct residual.
            residual.swap(direct_residual);
            direction = residual;
            rho_columns = residual_norm_sq;
        }
        // At most 128 updates; iteration 128 can check convergence but cannot update.
        if (iter == MAX_ITERATIONS) break;
        // Membership follows a possible restart, so a column whose direct residual is
        // too large resumes iterating in this same iteration.
        active.clear();
        for (Eigen::Index col = 0; col < rhs.cols(); ++col) {
            if (rho_columns(col) > RECURSIVE_TOLERANCE_SQ * rhs_norm_sq(col)) active.push_back(col);
        }
        const Matrix direction_products = Eigen::Index(active.size()) == rhs.cols()
                                              ? op.apply(direction)
                                              : op.apply(direction(Eigen::all, active));
        for (Eigen::Index slot = 0; slot < Eigen::Index(active.size()); ++slot) {
            const Eigen::Index col = active[slot];
            const double rho = rho_columns(col);
            const double curvature =
                direction.col(col).template cast<double>().dot(direction_products.col(slot).template cast<double>());
            // Positive curvature is required for an active direction of an SPD system.
            if (!(curvature > 0.) || !std::isfinite(curvature)) {
                throw IterativeSolveFailure("CG encountered nonpositive or nonfinite curvature");
            }
            const Scalar step_length = rho / curvature;
            solution.col(col) += step_length * direction.col(col);
            residual.col(col) -= step_length * direction_products.col(slot);
            const double new_rho = residual.col(col).template cast<double>().squaredNorm();
            direction.col(col) = residual.col(col) + static_cast<Scalar>(new_rho / rho) * direction.col(col);
            rho_columns(col) = new_rho;
        }
    }
    throw IterativeSolveFailure("CG failed to satisfy residual tolerance");
}

// Both precisions are instantiated here so that users need only the header.
template Eigen::MatrixXf BatchCG::solve_matrix<float>(const SymmetricOperator<float>&, const Eigen::MatrixXf&,
                                                      const Eigen::MatrixXf*);
template Eigen::MatrixXd BatchCG::solve_matrix<double>(const SymmetricOperator<double>&, const Eigen::MatrixXd&,
                                                       const Eigen::MatrixXd*);

} // namespace gcta_linalg
