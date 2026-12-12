#include "sparse_solver_raw.h"

#include <Sparse/Solve.h>

namespace infra {
namespace accelerate_sparse {

struct FactorHandle {
    SparseOpaqueFactorization_Double factor_{};
};

FactorHandle* factor_double(int dim, const long* col_starts, const int* row_indices, const double* values) {
    SparseAttributes_t attributes{};
    attributes.kind = SparseSymmetric;
    attributes.triangle = SparseLowerTriangle;
    SparseMatrix_Double sparse_matrix{};
    sparse_matrix.structure.rowCount = dim;
    sparse_matrix.structure.columnCount = dim;
    sparse_matrix.structure.columnStarts = const_cast<long*>(col_starts);
    sparse_matrix.structure.rowIndices = const_cast<int*>(row_indices);
    sparse_matrix.structure.attributes = attributes;
    sparse_matrix.structure.blockSize = 1;
    sparse_matrix.data = const_cast<double*>(values);

    SparseOpaqueFactorization_Double factor = SparseFactor(SparseFactorizationCholesky, sparse_matrix);
    if (factor.status != SparseStatusOK) {
        SparseCleanup(factor);
        return nullptr;
    }
    auto* handle = new FactorHandle();
    handle->factor_ = factor;
    return handle;
}

void destroy_double(FactorHandle* handle) {
    if (handle == nullptr) return;
    SparseCleanup(handle->factor_);
    delete handle;
}

void solve_double_matrix(const FactorHandle* handle, int dim, int num_cols, const double* rhs, int rhs_stride,
                         double* solution, int solution_stride) {
    DenseMatrix_Double rhs_view{dim, num_cols, rhs_stride, SparseAttributes_t{}, const_cast<double*>(rhs)};
    DenseMatrix_Double sol_view{dim, num_cols, solution_stride, SparseAttributes_t{}, solution};
    SparseSolve(handle->factor_, rhs_view, sol_view);
}

void solve_double_vector(const FactorHandle* handle, int dim, const double* rhs, double* solution) {
    DenseVector_Double rhs_view{dim, const_cast<double*>(rhs)};
    DenseVector_Double sol_view{dim, solution};
    SparseSolve(handle->factor_, rhs_view, sol_view);
}

bool solve_oneshot_double(int dim, const long* col_starts, const int* row_indices, const double* values,
                          const double* rhs, double* solution) {
    FactorHandle* handle = factor_double(dim, col_starts, row_indices, values);
    if (handle == nullptr) return false;
    solve_double_vector(handle, dim, rhs, solution);
    destroy_double(handle);
    return true;
}

bool solve_oneshot_float(int dim, const long* col_starts, const int* row_indices, const float* values,
                         const float* rhs, float* solution) {
    SparseAttributes_t attributes{};
    attributes.kind = SparseSymmetric;
    attributes.triangle = SparseLowerTriangle;
    SparseMatrix_Float sparse_matrix{};
    sparse_matrix.structure.rowCount = dim;
    sparse_matrix.structure.columnCount = dim;
    sparse_matrix.structure.columnStarts = const_cast<long*>(col_starts);
    sparse_matrix.structure.rowIndices = const_cast<int*>(row_indices);
    sparse_matrix.structure.attributes = attributes;
    sparse_matrix.structure.blockSize = 1;
    sparse_matrix.data = const_cast<float*>(values);

    SparseOpaqueFactorization_Float factor = SparseFactor(SparseFactorizationCholesky, sparse_matrix);
    if (factor.status != SparseStatusOK) {
        SparseCleanup(factor);
        return false;
    }
    DenseVector_Float rhs_view{dim, const_cast<float*>(rhs)};
    DenseVector_Float sol_view{dim, solution};
    SparseSolve(factor, rhs_view, sol_view);
    SparseCleanup(factor);
    return true;
}

} // namespace accelerate_sparse
} // namespace infra
