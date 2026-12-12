#include "infra/sparse_solver.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <cmath>
#include <iostream>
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
    }

    // Move construction and assignment keep the factorization intact.
    infra::SparseSpdSolver moved_ctor(std::move(solver));
    infra::SparseSpdSolver moved_assign;
    moved_assign = std::move(moved_ctor);
    if (!moved_assign.solve(Eigen::VectorXd::Ones(128), sol_vec)) return fail("moved solver failed");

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
    }

    return 0;
}
