// Accelerate-only 64-to-32-bit dimension/stride overflow checks for infra's
// symmetric eigendecomposition, LU dense inverse, and sparse solvers. Fake
// dense matrices claim Eigen::Index extents beyond INT_MAX while holding zero
// allocated elements (data() is null), so any dereference faults immediately
// and no multi-gigabyte allocation is needed. CMake builds this test only when
// the math backend is Accelerate.
#include "infra/matrix_inverse.h"
#include "infra/sparse_solver.h"
#include "infra/symmetric_eigen.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

template <typename Exception, typename Callable>
bool throws(const Callable& callable) {
    try {
        callable();
    } catch (const Exception&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

// m_storage.resize(0, rows, cols) sets m_rows/m_cols to rows/cols without
// allocating because the claimed element count is zero; m_data stays null and
// the base destructor frees null. Keep test extents with rows * cols within
// int64_t so Eigen's destructor never overflows computing m_rows * m_cols.
// Binding to Eigen::MatrixXd& or Eigen::MatrixXf& (or const ref) is a plain
// derived-to-base reference, with no implicit matrix copy.
template <typename Scalar>
class FakeDenseMatrix : public Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> {
  public:
    FakeDenseMatrix(Eigen::Index rows, Eigen::Index cols) {
        this->m_storage.resize(0, rows, cols);
    }
};

Eigen::Index int_limit_plus_one() {
    return static_cast<Eigen::Index>(std::numeric_limits<int>::max()) + 1;
}

Eigen::Index int_wrap_to_zero() {
    return static_cast<Eigen::Index>(1) << 32;
}

Eigen::MatrixXd make_spd_dense(int dim) {
    Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(dim, dim);
    for (int row = 0; row < dim; ++row) {
        matrix(row, row) = 4.0 + 0.25 * static_cast<double>(row % 3);
        if (row + 1 < dim) {
            matrix(row, row + 1) = 0.3;
            matrix(row + 1, row) = 0.3;
        }
    }
    return matrix;
}

Eigen::SparseMatrix<double, Eigen::ColMajor, int> make_sparse_spd(int dim) {
    Eigen::SparseMatrix<double, Eigen::ColMajor, int> matrix(dim, dim);
    matrix = make_spd_dense(dim).sparseView();
    matrix.makeCompressed();
    return matrix;
}

bool check_symmetric_eigen_overflow() {
    bool ok = true;
    for (const Eigen::Index huge_rows : {int_limit_plus_one(), int_wrap_to_zero()}) {
        FakeDenseMatrix<double> wide_double(huge_rows, 1);
        if (!throws<std::overflow_error>([&] { (void)infra::symmetric_eigen(wide_double); })) {
            std::cerr << "infra::symmetric_eigen accepted rows=" << huge_rows << '\n';
            ok = false;
        }
        FakeDenseMatrix<double> tall_double(huge_rows, 0);
        if (!throws<std::overflow_error>([&] { (void)infra::symmetric_eigen_values(tall_double); })) {
            std::cerr << "infra::symmetric_eigen_values accepted rows=" << huge_rows << '\n';
            ok = false;
        }
        FakeDenseMatrix<double> empty_cols_double(huge_rows, 0);
        if (!throws<std::overflow_error>([&] { (void)infra::symmetric_eigen(empty_cols_double); })) {
            std::cerr << "infra::symmetric_eigen accepted zero-column huge rows=" << huge_rows << '\n';
            ok = false;
        }

        FakeDenseMatrix<float> wide_float(huge_rows, 1);
        if (!throws<std::overflow_error>([&] { (void)infra::symmetric_eigen_float(wide_float); })) {
            std::cerr << "infra::symmetric_eigen_float accepted rows=" << huge_rows << '\n';
            ok = false;
        }
        FakeDenseMatrix<float> tall_float(huge_rows, 0);
        if (!throws<std::overflow_error>([&] { (void)infra::symmetric_eigen_values_float(tall_float); })) {
            std::cerr << "infra::symmetric_eigen_values_float accepted rows=" << huge_rows << '\n';
            ok = false;
        }
        FakeDenseMatrix<float> empty_cols_float(huge_rows, 0);
        if (!throws<std::overflow_error>([&] { (void)infra::symmetric_eigen_float(empty_cols_float); })) {
            std::cerr << "infra::symmetric_eigen_float accepted zero-column huge rows=" << huge_rows << '\n';
            ok = false;
        }
    }
    return ok;
}

bool check_inverse_lu_overflow() {
    bool ok = true;
    {
        FakeDenseMatrix<double> wrap_rows(int_wrap_to_zero(), 0);
        double logdet = 7.5;
        if (!throws<std::overflow_error>([&] { (void)matrix_operations::inverse_lu(wrap_rows, logdet); }) ||
            logdet != 7.5) {
            std::cerr << "inverse_lu accepted matrix.rows wrapping to zero\n";
            ok = false;
        }
    }
    for (const Eigen::Index huge_rows : {int_limit_plus_one(), int_wrap_to_zero()}) {
        FakeDenseMatrix<double> wide(huge_rows, 1);
        double logdet = 7.5;
        if (!throws<std::overflow_error>([&] { (void)matrix_operations::inverse_lu(wide, logdet); }) ||
            logdet != 7.5) {
            std::cerr << "inverse_lu accepted matrix.rows=" << huge_rows << '\n';
            ok = false;
        }
        FakeDenseMatrix<double> tall(huge_rows, 1);
        logdet = 7.5;
        if (!throws<std::overflow_error>([&] { (void)matrix_operations::inverse_lu(tall, logdet); }) ||
            logdet != 7.5) {
            std::cerr << "inverse_lu accepted tall matrix.rows=" << huge_rows << '\n';
            ok = false;
        }
    }

    // Normal, empty and singular behavior is unchanged.
    {
        Eigen::MatrixXd normal = make_spd_dense(4);
        const Eigen::MatrixXd reference = normal.inverse();
        double logdet = 0.0;
        if (!matrix_operations::inverse_lu(normal, logdet) || (normal - reference).norm() > 1e-10 ||
            std::abs(logdet - std::log(make_spd_dense(4).determinant())) > 1e-10) {
            std::cerr << "inverse_lu normal result changed\n";
            ok = false;
        }
        Eigen::MatrixXd empty(0, 0);
        logdet = 3.0;
        if (!matrix_operations::inverse_lu(empty, logdet) || logdet != 0.0) {
            std::cerr << "inverse_lu empty result changed\n";
            ok = false;
        }
        Eigen::MatrixXd singular = Eigen::MatrixXd::Zero(2, 2);
        if (matrix_operations::inverse_lu(singular, logdet)) {
            std::cerr << "inverse_lu singular rejection changed\n";
            ok = false;
        }
    }
    return ok;
}

template <typename Solver>
bool solve_fails_cleanly(const Solver& solver, const Eigen::MatrixXd& rhs, Eigen::MatrixXd& solution) {
    Eigen::MatrixXd guard_solution = solution;
    try {
        if (solver.solve(rhs, solution)) return false;
    } catch (...) {
        return false;
    }
    return solution.rows() == guard_solution.rows() && solution.cols() == guard_solution.cols() &&
           (solution.rows() == 0 || (solution - guard_solution).norm() == 0.0);
}

bool check_sparse_solver_overflow() {
    bool ok = true;
    const int dim = 4;
    const Eigen::SparseMatrix<double, Eigen::ColMajor, int> sparse = make_sparse_spd(dim);
    infra::SparseSpdSolver spd_solver;
    infra::SparseLdltSolver ldlt_solver;
    if (!spd_solver.compute(sparse) || !ldlt_solver.compute(sparse)) {
        std::cerr << "sparse setup factorization failed\n";
        return false;
    }

    for (const Eigen::Index huge_cols : {int_limit_plus_one(), int_wrap_to_zero(), int_wrap_to_zero() + 2}) {
        FakeDenseMatrix<double> huge_rhs(dim, huge_cols);
        Eigen::MatrixXd spd_out = Eigen::MatrixXd::Constant(dim, 1, 3.5);
        Eigen::MatrixXd ldlt_out = Eigen::MatrixXd::Constant(dim, 1, 5.25);
        if (!solve_fails_cleanly(spd_solver, huge_rhs, spd_out) ||
            !solve_fails_cleanly(ldlt_solver, huge_rhs, ldlt_out)) {
            std::cerr << "sparse solve accepted rhs.cols=" << huge_cols << '\n';
            ok = false;
        }
    }

    // Normal multi-RHS, zero-column RHS and mismatched-RHS results stay intact.
    {
        const Eigen::MatrixXd dense(sparse);
        const Eigen::MatrixXd rhs = Eigen::MatrixXd::Random(dim, 3);
        Eigen::MatrixXd spd_solution;
        Eigen::MatrixXd ldlt_solution;
        if (!spd_solver.solve(rhs, spd_solution) || (dense * spd_solution - rhs).norm() > 1e-10 * rhs.norm() ||
            !ldlt_solver.solve(rhs, ldlt_solution) || (dense * ldlt_solution - rhs).norm() > 1e-10 * rhs.norm()) {
            std::cerr << "sparse multi-RHS normal result changed\n";
            ok = false;
        }
        if (!spd_solver.solve(Eigen::MatrixXd(dim, 0), spd_solution) || spd_solution.rows() != dim ||
            spd_solution.cols() != 0 || !ldlt_solver.solve(Eigen::MatrixXd(dim, 0), ldlt_solution) ||
            ldlt_solution.rows() != dim || ldlt_solution.cols() != 0) {
            std::cerr << "sparse zero-column RHS result changed\n";
            ok = false;
        }
        Eigen::MatrixXd untouched = Eigen::MatrixXd::Ones(2, 2);
        if (spd_solver.solve(Eigen::MatrixXd(dim + 1, 2), untouched) ||
            ldlt_solver.solve(Eigen::MatrixXd(dim + 1, 2), untouched)) {
            std::cerr << "sparse mismatched RHS rejection changed\n";
            ok = false;
        }
    }
    return ok;
}

} // namespace

int main() {
    if (!check_symmetric_eigen_overflow()) return 1;
    if (!check_inverse_lu_overflow()) return 2;
    if (!check_sparse_solver_overflow()) return 3;
    std::cout << "infra_index_overflow_test: all checks passed\n";
    return 0;
}
