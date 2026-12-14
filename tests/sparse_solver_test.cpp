#include "infra/sparse_solver.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>

namespace {

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

template <typename Scalar, typename StorageIndex>
Eigen::SparseMatrix<Scalar, Eigen::ColMajor, StorageIndex> make_spd(int dim) {
    std::vector<Eigen::Triplet<Scalar>> triplets;
    triplets.reserve(static_cast<std::size_t>(dim) * 5);
    for (int col = 0; col < dim; col++) {
        triplets.emplace_back(col, col, static_cast<Scalar>(4.0 + (col % 5) * 0.25));
        if (col + 1 < dim) {
            const Scalar val = static_cast<Scalar>(0.3);
            triplets.emplace_back(col + 1, col, val);
            triplets.emplace_back(col, col + 1, val);
        }
        if (col + 2 < dim) {
            const Scalar val = static_cast<Scalar>(-0.1);
            triplets.emplace_back(col + 2, col, val);
            triplets.emplace_back(col, col + 2, val);
        }
    }
    Eigen::SparseMatrix<Scalar, Eigen::ColMajor, StorageIndex> matrix(dim, dim);
    matrix.setFromTriplets(triplets.begin(), triplets.end());
    matrix.makeCompressed();
    return matrix;
}

// Strict subset of make_spd's structure: only the diagonal and the first band.
template <typename Scalar, typename StorageIndex>
Eigen::SparseMatrix<Scalar, Eigen::ColMajor, StorageIndex> make_tridiagonal(int dim) {
    std::vector<Eigen::Triplet<Scalar>> triplets;
    triplets.reserve(static_cast<std::size_t>(dim) * 3);
    for (int col = 0; col < dim; col++) {
        triplets.emplace_back(col, col, static_cast<Scalar>(4.5));
        if (col + 1 < dim) {
            const Scalar val = static_cast<Scalar>(0.25);
            triplets.emplace_back(col + 1, col, val);
            triplets.emplace_back(col, col + 1, val);
        }
    }
    Eigen::SparseMatrix<Scalar, Eigen::ColMajor, StorageIndex> matrix(dim, dim);
    matrix.setFromTriplets(triplets.begin(), triplets.end());
    matrix.makeCompressed();
    return matrix;
}

// Same structure as make_spd(dim), so a symbolic pattern built from make_spd
// can be reused for numeric factors with these values (including explicit
// zeros, which keep the structural entries).
Eigen::SparseMatrix<double, Eigen::ColMajor, int> make_banded_from_diagonal(const Eigen::VectorXd& diagonal,
                                                                            double off_diagonal) {
    const int dim = static_cast<int>(diagonal.size());
    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(static_cast<std::size_t>(dim) * 5);
    for (int col = 0; col < dim; col++) {
        triplets.emplace_back(col, col, diagonal[col]);
        if (col + 1 < dim) {
            triplets.emplace_back(col + 1, col, off_diagonal);
            triplets.emplace_back(col, col + 1, off_diagonal);
        }
        if (col + 2 < dim) {
            triplets.emplace_back(col + 2, col, off_diagonal);
            triplets.emplace_back(col, col + 2, off_diagonal);
        }
    }
    Eigen::SparseMatrix<double, Eigen::ColMajor, int> matrix(dim, dim);
    matrix.setFromTriplets(triplets.begin(), triplets.end());
    matrix.makeCompressed();
    return matrix;
}

// Lower entry (dim - 1, 0) is outside every make_spd pattern.
Eigen::SparseMatrix<double, Eigen::ColMajor, int> make_outside_pattern(int dim) {
    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(static_cast<std::size_t>(dim) * 2);
    for (int row = 0; row < dim; row++) {
        triplets.emplace_back(row, 0, row == 0 ? 4.0 : 0.1);
    }
    for (int col = 1; col < dim; col++) {
        triplets.emplace_back(col, col, 4.0);
    }
    Eigen::SparseMatrix<double, Eigen::ColMajor, int> matrix(dim, dim);
    matrix.setFromTriplets(triplets.begin(), triplets.end());
    matrix.makeCompressed();
    return matrix;
}

// 3x3 SPD matrix whose first column stores its lower entries in descending
// order, which Eigen would normally never produce. Both backends need the
// canonical column order, so the extraction must sort it.
Eigen::SparseMatrix<double, Eigen::ColMajor, int> make_unsorted_spd() {
    Eigen::SparseMatrix<double, Eigen::ColMajor, int> matrix(3, 3);
    matrix.resizeNonZeros(6);
    const int outer_index[4] = {0, 3, 5, 6};
    const int inner_index[6] = {2, 1, 0, 1, 2, 2};
    const double values[6] = {1.0, 1.0, 4.0, 4.0, 1.0, 4.0};
    for (int col = 0; col <= 3; col++) matrix.outerIndexPtr()[col] = outer_index[col];
    for (int entry = 0; entry < 6; entry++) {
        matrix.innerIndexPtr()[entry] = inner_index[entry];
        matrix.valuePtr()[entry] = values[entry];
    }
    return matrix;
}

double dense_log_determinant(const Eigen::MatrixXd& dense) {
    Eigen::LDLT<Eigen::MatrixXd> dense_solver(dense);
    if (dense_solver.info() != Eigen::Success) return std::numeric_limits<double>::quiet_NaN();
    return dense_solver.vectorD().array().log().sum();
}

bool close(double left, double right, double tolerance) {
    return std::abs(left - right) <= tolerance * std::max(1.0, std::abs(right));
}

bool has_negative(const Eigen::VectorXd& values) {
    for (Eigen::Index idx = 0; idx < values.size(); idx++) {
        if (values[idx] < 0.0) return true;
    }
    return false;
}

} // namespace

int main() {
    // Uncomputed solver rejects solves cleanly.
    infra::SparseSpdSolver solver;
    Eigen::MatrixXd sol_mat;
    Eigen::VectorXd sol_vec;
    if (solver.solve(Eigen::MatrixXd::Ones(2, 2), sol_mat) || solver.solve(Eigen::VectorXd::Ones(2), sol_vec)) {
        return fail("uncomputed solver accepted solve");
    }

    // Rectangular matrix rejected.
    Eigen::SparseMatrix<double, Eigen::ColMajor, int> rect(2, 3);
    if (solver.compute(rect)) return fail("rectangular matrix was accepted");

    // Empty matrix succeeds for both matrix and vector solves.
    Eigen::SparseMatrix<double, Eigen::ColMajor, int> empty(0, 0);
    if (!solver.compute(empty) || !solver.solve(Eigen::MatrixXd(0, 3), sol_mat) ||
        !solver.solve(Eigen::VectorXd(0), sol_vec)) {
        return fail("empty matrix solve failed");
    }

    // Non-positive-definite matrix rejected cleanly.
    Eigen::SparseMatrix<double, Eigen::ColMajor, int> indefinite(2, 2);
    indefinite.insert(0, 0) = -1.0;
    indefinite.insert(1, 1) = 1.0;
    indefinite.makeCompressed();
    if (solver.compute(indefinite)) return fail("indefinite matrix was accepted");

    // Dense reference comparison for multi-RHS and single-RHS solves + recompute & move.
    for (const int dim : {1, 16, 128}) {
        const auto sparse = make_spd<double, int>(dim);
        if (!solver.compute(sparse)) return fail("SPD factorization failed");
        const Eigen::MatrixXd dense(sparse);

        Eigen::MatrixXd rhs_mat(dim, 4);
        for (int col = 0; col < 4; col++) {
            for (int row = 0; row < dim; row++) {
                rhs_mat(row, col) = static_cast<double>(((row * 13 + col * 29) % 19) - 9) * 0.1;
            }
        }
        if (!solver.solve(rhs_mat, sol_mat)) return fail("multi-RHS solve failed");
        if ((dense * sol_mat - rhs_mat).norm() > 1e-10 * rhs_mat.norm()) {
            return fail("multi-RHS solve residual too large");
        }
        if (!solver.solve(Eigen::MatrixXd(dim, 0), sol_mat) || sol_mat.cols() != 0) {
            return fail("zero-column RHS solve failed");
        }

        const Eigen::VectorXd rhs_vec = rhs_mat.col(0);
        if (!solver.solve(rhs_vec, sol_vec)) return fail("vector solve failed");
        if ((dense * sol_vec - rhs_vec).norm() > 1e-10 * rhs_vec.norm()) {
            return fail("vector solve residual too large");
        }
        if (solver.solve(Eigen::MatrixXd::Ones(dim + 1, 2), sol_mat) ||
            solver.solve(Eigen::VectorXd::Ones(dim + 1), sol_vec)) {
            return fail("mismatched SPD RHS was accepted");
        }
    }

    // Move construction and assignment keep the factorization intact.
    infra::SparseSpdSolver moved_ctor(std::move(solver));
    infra::SparseSpdSolver moved_assign;
    moved_assign = std::move(moved_ctor);
    if (!moved_assign.solve(Eigen::VectorXd::Ones(128), sol_vec)) return fail("moved solver failed");

    // LDLT: uncomputed queries and an invalid pattern are rejected.
    {
        infra::SparseLdltSolver ldlt_solver;
        infra::SparseSymbolicPattern invalid_pattern;
        Eigen::VectorXd diagonal;
        double logdet = 0.0;
        if (invalid_pattern.valid()) return fail("default pattern reported itself valid");
        if (ldlt_solver.diagonal(diagonal) || ldlt_solver.log_determinant(logdet) ||
            ldlt_solver.solve(Eigen::MatrixXd::Ones(2, 2), sol_mat) ||
            ldlt_solver.solve(Eigen::VectorXd::Ones(2), sol_vec)) {
            return fail("uncomputed LDLT solver accepted a query");
        }
        if (ldlt_solver.factorize(invalid_pattern, empty)) return fail("invalid pattern was accepted");
        if (ldlt_solver.factorize(invalid_pattern, rect)) return fail("rectangular matrix was accepted");
        if (ldlt_solver.compute(rect)) return fail("rectangular matrix was accepted by LDLT");
        if (invalid_pattern.analyze(rect)) return fail("rectangular pattern was accepted");
    }

    // LDLT: empty 0x0 matrix behaves like the SPD solver.
    {
        infra::SparseLdltSolver ldlt_solver;
        infra::SparseSymbolicPattern empty_pattern;
        Eigen::VectorXd diagonal;
        double logdet = 1.0;
        if (!ldlt_solver.compute(empty)) return fail("empty LDLT factorization failed");
        if (!ldlt_solver.diagonal(diagonal) || diagonal.size() != 0) return fail("empty LDLT diagonal failed");
        if (!ldlt_solver.log_determinant(logdet) || logdet != 0.0) return fail("empty LDLT logdet failed");
        if (!ldlt_solver.solve(Eigen::MatrixXd(0, 3), sol_mat) || sol_mat.rows() != 0 || sol_mat.cols() != 3) {
            return fail("empty LDLT multi-RHS solve failed");
        }
        if (!ldlt_solver.solve(Eigen::VectorXd(0), sol_vec) || sol_vec.size() != 0) {
            return fail("empty LDLT vector solve failed");
        }
        if (ldlt_solver.solve(Eigen::VectorXd::Ones(1), sol_vec)) return fail("mismatched LDLT RHS was accepted");
        if (!empty_pattern.analyze(empty) || !empty_pattern.valid()) return fail("empty pattern analysis failed");
        if (!ldlt_solver.factorize(empty_pattern, empty)) return fail("empty pattern factorization failed");
        Eigen::SparseMatrix<double, Eigen::ColMajor, int> empty_other(1, 1);
        if (ldlt_solver.factorize(empty_pattern, empty_other)) return fail("empty pattern accepted a 1x1 matrix");
    }

    // LDLT: standalone compute, diagonal, log determinant and solves.
    for (const int dim : {1, 16, 128}) {
        const auto sparse = make_spd<double, int>(dim);
        const Eigen::MatrixXd dense(sparse);
        infra::SparseLdltSolver ldlt_solver;
        if (!ldlt_solver.compute(sparse)) return fail("LDLT factorization failed");

        Eigen::VectorXd diagonal;
        if (!ldlt_solver.diagonal(diagonal) || diagonal.size() != dim) return fail("LDLT diagonal failed");
        double logdet = 0.0;
        if (!ldlt_solver.log_determinant(logdet)) return fail("LDLT logdet failed");
        if (!close(logdet, dense_log_determinant(dense), 1e-10)) return fail("LDLT logdet differs from dense LDLT");

        Eigen::MatrixXd rhs_mat(dim, 4);
        for (int col = 0; col < 4; col++) {
            for (int row = 0; row < dim; row++) {
                rhs_mat(row, col) = static_cast<double>(((row * 7 + col * 11) % 23) - 11) * 0.1;
            }
        }
        if (!ldlt_solver.solve(rhs_mat, sol_mat)) return fail("LDLT multi-RHS solve failed");
        if ((dense * sol_mat - rhs_mat).norm() > 1e-10 * rhs_mat.norm()) {
            return fail("LDLT multi-RHS solve residual too large");
        }
        if (!ldlt_solver.solve(Eigen::MatrixXd(dim, 0), sol_mat) || sol_mat.cols() != 0) {
            return fail("LDLT zero-column RHS solve failed");
        }
        if (!ldlt_solver.solve(rhs_mat.col(0), sol_vec)) return fail("LDLT vector solve failed");
        if ((dense * sol_vec - rhs_mat.col(0)).norm() > 1e-10 * rhs_mat.col(0).norm()) {
            return fail("LDLT vector solve residual too large");
        }
        if (ldlt_solver.solve(Eigen::VectorXd::Ones(dim + 1), sol_vec)) {
            return fail("mismatched LDLT RHS was accepted");
        }
        if (ldlt_solver.solve(Eigen::MatrixXd::Ones(dim + 1, 2), sol_mat)) {
            return fail("mismatched LDLT matrix RHS was accepted");
        }
    }

    // Unsorted inner indices are canonicalized when a pattern is analyzed.
    {
        const auto unsorted = make_unsorted_spd();
        infra::SparseSymbolicPattern unsorted_pattern;
        if (!unsorted_pattern.analyze(unsorted) || !unsorted_pattern.valid()) {
            return fail("unsorted pattern analysis failed");
        }
        const auto sorted = make_spd<double, int>(3);
        const Eigen::MatrixXd dense(sorted);
        const Eigen::VectorXd rhs = Eigen::VectorXd::LinSpaced(3, 1.0, 3.0);
        infra::SparseLdltSolver ldlt_solver;
        if (!ldlt_solver.factorize(unsorted_pattern, sorted)) return fail("unsorted pattern factorization failed");
        double logdet = 0.0;
        if (!ldlt_solver.log_determinant(logdet)) return fail("unsorted pattern logdet failed");
        if (!close(logdet, dense_log_determinant(dense), 1e-10)) {
            return fail("unsorted pattern logdet differs from dense LDLT");
        }
        if (!ldlt_solver.solve(rhs, sol_vec)) return fail("unsorted pattern solve failed");
        if ((dense * sol_vec - rhs).norm() > 1e-10 * rhs.norm()) {
            return fail("unsorted pattern solve residual too large");
        }
    }

    // Symbolic pattern: repeated factorization, a strict structural subset, and
    // an out-of-pattern entry.
    {
        const int dim = 64;
        const auto sparse = make_spd<double, int>(dim);
        const auto subset = make_tridiagonal<double, int>(dim);
        infra::SparseSymbolicPattern symbolic_pattern;
        if (!symbolic_pattern.analyze(sparse) || !symbolic_pattern.valid()) {
            return fail("symbolic pattern analysis failed");
        }

        infra::SparseLdltSolver ldlt_solver;
        for (int rep = 0; rep < 3; rep++) {
            Eigen::SparseMatrix<double, Eigen::ColMajor, int> scaled = sparse;
            scaled *= (1.0 + 0.5 * rep);
            if (!ldlt_solver.factorize(symbolic_pattern, scaled)) return fail("pattern factorization failed");
            Eigen::VectorXd diagonal;
            if (!ldlt_solver.diagonal(diagonal) || diagonal.size() != dim) {
                return fail("pattern diagonal failed");
            }
            double logdet = 0.0;
            if (!ldlt_solver.log_determinant(logdet)) return fail("pattern logdet failed");
            const Eigen::MatrixXd dense(scaled);
            if (!close(logdet, dense_log_determinant(dense), 1e-10)) {
                return fail("pattern logdet differs from dense LDLT");
            }
            Eigen::VectorXd rhs = Eigen::VectorXd::LinSpaced(dim, -1.0, 2.0);
            if (!ldlt_solver.solve(rhs, sol_vec)) return fail("pattern vector solve failed");
            if ((dense * sol_vec - rhs).norm() > 1e-10 * rhs.norm()) {
                return fail("pattern vector solve residual too large");
            }
        }

        // The subset omits the second band; its entries are filled with 0.0.
        if (!ldlt_solver.factorize(symbolic_pattern, subset)) return fail("subset factorization failed");
        const Eigen::MatrixXd dense_subset(subset);
        double subset_logdet = 0.0;
        if (!ldlt_solver.log_determinant(subset_logdet)) return fail("subset logdet failed");
        if (!close(subset_logdet, dense_log_determinant(dense_subset), 1e-10)) {
            return fail("subset logdet differs from dense LDLT");
        }

        // A lower entry outside the analyzed pattern must be rejected.
        const auto outside = make_outside_pattern(dim);
        if (ldlt_solver.factorize(symbolic_pattern, outside)) {
            return fail("out-of-pattern entry was accepted");
        }

        // A wrong dimension must be rejected before touching the backend.
        Eigen::SparseMatrix<double, Eigen::ColMajor, int> wrong_dim(dim + 1, dim + 1);
        if (ldlt_solver.factorize(symbolic_pattern, wrong_dim)) return fail("wrong dimension was accepted");
        Eigen::SparseMatrix<double, Eigen::ColMajor, int> wrong_rect(dim, dim + 1);
        if (ldlt_solver.factorize(symbolic_pattern, wrong_rect)) return fail("rectangular matrix was accepted");

        // Uncompressed matrices are accepted through both the pattern and the
        // numeric stage.
        Eigen::SparseMatrix<double, Eigen::ColMajor, int> uncompressed(dim, dim);
        for (int col = 0; col < dim; col++) {
            uncompressed.insert(col, col) = 4.5;
            if (col + 1 < dim) {
                uncompressed.insert(col + 1, col) = 0.25;
                uncompressed.insert(col, col + 1) = 0.25;
            }
        }
        if (uncompressed.isCompressed()) return fail("test matrix unexpectedly compressed");
        infra::SparseSymbolicPattern uncompressed_pattern;
        if (!uncompressed_pattern.analyze(uncompressed) || !uncompressed_pattern.valid()) {
            return fail("uncompressed pattern analysis failed");
        }
        infra::SparseLdltSolver uncompressed_solver;
        if (!uncompressed_solver.factorize(uncompressed_pattern, uncompressed)) {
            return fail("uncompressed factorization failed");
        }
        const Eigen::MatrixXd dense_uncompressed(uncompressed);
        if (!uncompressed_solver.solve(Eigen::VectorXd::Ones(dim), sol_vec)) {
            return fail("uncompressed solve failed");
        }
        if ((dense_uncompressed * sol_vec - Eigen::VectorXd::Ones(dim)).norm() > 1e-10 * std::sqrt(dim)) {
            return fail("uncompressed solve residual too large");
        }
    }

    // Indefinite matrices factorize (negative pivot) and report NaN logdet.
    {
        const int dim = 3;
        Eigen::VectorXd indefinite_diagonal(dim);
        indefinite_diagonal << -1.0, 1.0, 1.0;
        const auto indefinite_matrix = make_banded_from_diagonal(indefinite_diagonal, 0.0);
        const auto pattern_source = make_spd<double, int>(dim);

        infra::SparseLdltSolver computed_solver;
        if (!computed_solver.compute(indefinite_matrix)) return fail("indefinite LDLT was rejected");
        Eigen::VectorXd computed_diagonal;
        if (!computed_solver.diagonal(computed_diagonal) || !has_negative(computed_diagonal)) {
            return fail("indefinite LDLT diagonal has no negative entry");
        }
        double computed_logdet = 0.0;
        if (!computed_solver.log_determinant(computed_logdet)) return fail("indefinite LDLT logdet failed");
        if (!std::isnan(computed_logdet)) return fail("indefinite LDLT logdet is not NaN");

        infra::SparseSymbolicPattern indefinite_pattern;
        if (!indefinite_pattern.analyze(pattern_source)) return fail("indefinite pattern analysis failed");
        infra::SparseLdltSolver factorized_solver;
        if (!factorized_solver.factorize(indefinite_pattern, indefinite_matrix)) {
            return fail("indefinite pattern factorization failed");
        }
        Eigen::VectorXd factorized_diagonal;
        if (!factorized_solver.diagonal(factorized_diagonal) || !has_negative(factorized_diagonal)) {
            return fail("factorized indefinite diagonal has no negative entry");
        }
        double factorized_logdet = 0.0;
        if (!factorized_solver.log_determinant(factorized_logdet)) {
            return fail("factorized indefinite logdet failed");
        }
        if (!std::isnan(factorized_logdet)) return fail("factorized indefinite logdet is not NaN");
    }

    // A singular matrix with an explicit zero diagonal is rejected.
    {
        const int dim = 3;
        Eigen::VectorXd singular_diagonal(dim);
        singular_diagonal << 1.0, 0.0, 1.0;
        const auto singular_matrix = make_banded_from_diagonal(singular_diagonal, 0.0);
        const auto pattern_source = make_spd<double, int>(dim);

        infra::SparseLdltSolver computed_solver;
        if (computed_solver.compute(singular_matrix)) return fail("singular LDLT matrix was accepted");

        infra::SparseSymbolicPattern singular_pattern;
        if (!singular_pattern.analyze(pattern_source)) return fail("singular pattern analysis failed");
        infra::SparseLdltSolver factorized_solver;
        if (factorized_solver.factorize(singular_pattern, singular_matrix)) {
            return fail("singular pattern factorization was accepted");
        }
    }

    // A pattern with no structural entries is valid; its numeric factorization
    // is the all-zero matrix, which is singular on every backend.
    {
        Eigen::SparseMatrix<double, Eigen::ColMajor, int> zero_structure(2, 2);
        zero_structure.makeCompressed();
        infra::SparseSymbolicPattern zero_pattern;
        if (!zero_pattern.analyze(zero_structure) || !zero_pattern.valid()) {
            return fail("empty-structure pattern analysis failed");
        }
        infra::SparseLdltSolver zero_solver;
        if (zero_solver.factorize(zero_pattern, zero_structure)) {
            return fail("all-zero pattern factorization was accepted");
        }
    }

    // Move construction and assignment for the pattern and the solver.
    {
        const int dim = 32;
        const auto sparse = make_spd<double, int>(dim);
        infra::SparseSymbolicPattern pattern;
        if (!pattern.analyze(sparse)) return fail("move pattern analysis failed");
        infra::SparseSymbolicPattern moved_pattern(std::move(pattern));
        infra::SparseSymbolicPattern assigned_pattern;
        assigned_pattern = std::move(moved_pattern);
        if (!assigned_pattern.valid()) return fail("moved pattern is not valid");

        infra::SparseLdltSolver ldlt_solver;
        if (!ldlt_solver.factorize(assigned_pattern, sparse)) return fail("moved pattern factorization failed");
        infra::SparseLdltSolver moved_solver(std::move(ldlt_solver));
        infra::SparseLdltSolver assigned_solver;
        assigned_solver = std::move(moved_solver);
        const Eigen::MatrixXd dense(sparse);
        const Eigen::VectorXd rhs = Eigen::VectorXd::LinSpaced(dim, -1.0, 2.0);
        if (!assigned_solver.solve(rhs, sol_vec)) return fail("moved LDLT solver failed");
        if ((dense * sol_vec - rhs).norm() > 1e-10 * rhs.norm()) {
            return fail("moved LDLT solver residual too large");
        }
    }

    // Concurrent factorization against a shared pattern and concurrent solves
    // against a shared const solver.
    {
        const int dim = 200;
        const int num_tasks = 8;
        const auto sparse = make_spd<double, int>(dim);
        const Eigen::MatrixXd dense(sparse);
        Eigen::MatrixXd rhs(dim, 3);
        for (int col = 0; col < 3; col++) {
            for (int row = 0; row < dim; row++) {
                rhs(row, col) = static_cast<double>(((row * 5 + col * 17) % 13) - 6) * 0.2;
            }
        }

        infra::SparseSymbolicPattern shared_pattern;
        if (!shared_pattern.analyze(sparse)) return fail("concurrent pattern analysis failed");

        std::vector<uint8_t> factor_ok(static_cast<std::size_t>(num_tasks), 0);
        #pragma omp parallel for schedule(static)
        for (int task = 0; task < num_tasks; task++) {
            Eigen::SparseMatrix<double, Eigen::ColMajor, int> scaled = sparse;
            scaled *= (1.0 + 0.1 * task);
            infra::SparseLdltSolver local_solver;
            if (!local_solver.factorize(shared_pattern, scaled)) continue;
            Eigen::MatrixXd solution;
            if (!local_solver.solve(rhs, solution)) continue;
            const Eigen::MatrixXd scaled_dense(scaled);
            if ((scaled_dense * solution - rhs).norm() > 1e-10 * rhs.norm()) continue;
            factor_ok[static_cast<std::size_t>(task)] = 1;
        }
        for (int task = 0; task < num_tasks; task++) {
            if (!factor_ok[static_cast<std::size_t>(task)]) return fail("concurrent factorization failed");
        }

        infra::SparseLdltSolver shared_solver;
        if (!shared_solver.factorize(shared_pattern, sparse)) return fail("shared solver factorization failed");
        const infra::SparseLdltSolver& const_solver = shared_solver;
        std::vector<uint8_t> solve_ok(static_cast<std::size_t>(num_tasks), 0);
        #pragma omp parallel for schedule(static)
        for (int task = 0; task < num_tasks; task++) {
            Eigen::MatrixXd solution;
            if (!const_solver.solve(rhs, solution)) continue;
            if ((dense * solution - rhs).norm() > 1e-10 * rhs.norm()) continue;
            Eigen::VectorXd column_solution;
            if (!const_solver.solve(rhs.col(task % 3), column_solution)) continue;
            if ((dense * column_solution - rhs.col(task % 3)).norm() > 1e-10 * rhs.col(task % 3).norm()) continue;
            solve_ok[static_cast<std::size_t>(task)] = 1;
        }
        for (int task = 0; task < num_tasks; task++) {
            if (!solve_ok[static_cast<std::size_t>(task)]) return fail("concurrent solve failed");
        }
    }

    // One-shot long-long double and float solves (SBLUP path).
    {
        Eigen::SparseMatrix<double, Eigen::ColMajor, long long> empty_d(0, 0);
        Eigen::VectorXd out_d;
        if (!infra::sparse_spd_solve(empty_d, Eigen::VectorXd(0), out_d) || out_d.size() != 0) {
            return fail("empty one-shot double solve failed");
        }
        const auto sp_d = make_spd<double, long long>(64);
        const Eigen::VectorXd rhs_d = Eigen::VectorXd::LinSpaced(64, -1.0, 2.0);
        if (!infra::sparse_spd_solve(sp_d, rhs_d, out_d)) return fail("one-shot double solve failed");
        const Eigen::MatrixXd dense_d(sp_d);
        if ((dense_d * out_d - rhs_d).norm() > 1e-10 * rhs_d.norm()) return fail("one-shot double residual too large");
        if (infra::sparse_spd_solve(sp_d, Eigen::VectorXd::Ones(10), out_d)) {
            return fail("mismatched double RHS was accepted");
        }
        Eigen::SparseMatrix<double, Eigen::ColMajor, long long> rect_d(2, 3);
        if (infra::sparse_spd_solve(rect_d, Eigen::VectorXd::Ones(2), out_d)) {
            return fail("rectangular one-shot double matrix was accepted");
        }

        Eigen::SparseMatrix<double, Eigen::ColMajor, long long> bad_d(2, 2);
        bad_d.insert(0, 0) = -2.0;
        bad_d.insert(1, 1) = 1.0;
        bad_d.makeCompressed();
        if (infra::sparse_spd_solve(bad_d, Eigen::VectorXd::Ones(2), out_d)) {
            return fail("indefinite one-shot double matrix was accepted");
        }

        const auto sp_f = make_spd<float, long long>(64);
        const Eigen::VectorXf rhs_f = Eigen::VectorXf::LinSpaced(64, -1.0f, 2.0f);
        Eigen::VectorXf out_f;
        Eigen::SparseMatrix<float, Eigen::ColMajor, long long> empty_f(0, 0);
        if (!infra::sparse_spd_solve(empty_f, Eigen::VectorXf(0), out_f) || out_f.size() != 0) {
            return fail("empty one-shot float solve failed");
        }
        if (!infra::sparse_spd_solve(sp_f, rhs_f, out_f)) return fail("one-shot float solve failed");
        const Eigen::MatrixXf dense_f(sp_f);
        if ((dense_f * out_f - rhs_f).norm() > 1e-4f * rhs_f.norm()) return fail("one-shot float residual too large");
        Eigen::SparseMatrix<float, Eigen::ColMajor, long long> bad_f(2, 2);
        bad_f.insert(0, 0) = -2.0f;
        bad_f.insert(1, 1) = 1.0f;
        bad_f.makeCompressed();
        if (infra::sparse_spd_solve(bad_f, Eigen::VectorXf::Ones(2), out_f)) {
            return fail("indefinite one-shot float matrix was accepted");
        }
        if (infra::sparse_spd_solve(sp_f, Eigen::VectorXf::Ones(10), out_f)) {
            return fail("mismatched float RHS was accepted");
        }
        Eigen::SparseMatrix<float, Eigen::ColMajor, long long> rect_f(2, 3);
        if (infra::sparse_spd_solve(rect_f, Eigen::VectorXf::Ones(2), out_f)) {
            return fail("rectangular one-shot float matrix was accepted");
        }
    }

    return 0;
}
