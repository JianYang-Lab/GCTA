#include "sparse_solver_raw.h"

#include <Sparse/Solve.h>

#include <cstdlib>

namespace infra {
namespace accelerate_sparse {

struct FactorHandle {
    SparseOpaqueFactorization_Double factor_{};
};

struct SymbolicHandle {
    SparseOpaqueSymbolicFactorization sym_{};
};

namespace {

SparseMatrixStructure make_ldlt_structure(int dim, const long* col_starts, const int* row_indices) {
    SparseAttributes_t attributes{};
    attributes.kind = SparseSymmetric;
    attributes.triangle = SparseLowerTriangle;
    SparseMatrixStructure structure{};
    structure.rowCount = dim;
    structure.columnCount = dim;
    structure.columnStarts = const_cast<long*>(col_starts);
    structure.rowIndices = const_cast<int*>(row_indices);
    structure.attributes = attributes;
    structure.blockSize = 1;
    return structure;
}

SparseMatrix_Double make_ldlt_matrix(int dim, const long* col_starts, const int* row_indices,
                                     const double* values) {
    SparseMatrix_Double sparse_matrix{};
    sparse_matrix.structure = make_ldlt_structure(dim, col_starts, row_indices);
    sparse_matrix.data = const_cast<double*>(values);
    return sparse_matrix;
}

SparseSymbolicFactorOptions ldlt_symbolic_options() {
    SparseSymbolicFactorOptions options{};
    options.control = SparseDefaultControl;
    options.orderMethod = SparseOrderDefault;
    // Accelerate dereferences these callbacks even though the header documents
    // NULL as "use the system allocator", so spell the default allocator out.
    options.malloc = std::malloc;
    options.free = std::free;
    return options;
}

SparseNumericFactorOptions ldlt_numeric_options() {
    // Scaling stays the identity so the factorization is A = P L D L' P' and
    // det(A) = prod(D), matching Eigen::SimplicialLDLT::vectorD().
    SparseNumericFactorOptions options{};
    options.control = SparseDefaultControl;
    options.scalingMethod = SparseScalingUser;
    options.scaling = nullptr;
    return options;
}

} // namespace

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

SymbolicHandle* analyze_ldlt_double(int dim, const long* col_starts, const int* row_indices) {
    SparseMatrixStructure structure = make_ldlt_structure(dim, col_starts, row_indices);
    SparseOpaqueSymbolicFactorization symbolic =
        SparseFactor(SparseFactorizationLDLTUnpivoted, structure, ldlt_symbolic_options());
    if (symbolic.status != SparseStatusOK) {
        SparseCleanup(symbolic);
        return nullptr;
    }
    auto* handle = new SymbolicHandle();
    handle->sym_ = symbolic;
    return handle;
}

void destroy_symbolic(SymbolicHandle* handle) {
    if (handle == nullptr) return;
    SparseCleanup(handle->sym_);
    delete handle;
}

FactorHandle* factor_ldlt_double(int dim, const long* col_starts, const int* row_indices, const double* values) {
    SparseMatrix_Double sparse_matrix = make_ldlt_matrix(dim, col_starts, row_indices, values);
    SparseOpaqueSymbolicFactorization symbolic =
        SparseFactor(SparseFactorizationLDLTUnpivoted, sparse_matrix.structure, ldlt_symbolic_options());
    if (symbolic.status != SparseStatusOK) {
        SparseCleanup(symbolic);
        return nullptr;
    }
    SparseOpaqueFactorization_Double factor = SparseFactor(symbolic, sparse_matrix, ldlt_numeric_options());
    // The numeric factor retains the symbolic object, so it can be released
    // here even when the caller keeps using the factorization.
    SparseCleanup(symbolic);
    if (factor.status != SparseStatusOK) {
        SparseCleanup(factor);
        return nullptr;
    }
    auto* handle = new FactorHandle();
    handle->factor_ = factor;
    return handle;
}

FactorHandle* factor_ldlt_symbolic_double(const SymbolicHandle* symbolic, int dim, const long* col_starts,
                                          const int* row_indices, const double* values) {
    SparseMatrix_Double sparse_matrix = make_ldlt_matrix(dim, col_starts, row_indices, values);
    SparseOpaqueFactorization_Double factor = SparseFactor(symbolic->sym_, sparse_matrix, ldlt_numeric_options());
    if (factor.status != SparseStatusOK) {
        SparseCleanup(factor);
        return nullptr;
    }
    auto* handle = new FactorHandle();
    handle->factor_ = factor;
    return handle;
}

void extract_ldlt_diagonal_double(const FactorHandle* handle, int dim, double* diagonal) {
    SparseOpaqueSubfactor_Double subfactor_d = SparseCreateSubfactor(SparseSubfactorD, handle->factor_);
    // D is block diagonal and unpivoted LDLT only has 1x1 blocks, so
    // multiplying D by a vector of ones yields its diagonal.
    for (int i = 0; i < dim; i++) diagonal[i] = 1.0;
    DenseVector_Double diagonal_view{dim, diagonal};
    SparseMultiply(subfactor_d, diagonal_view);
    SparseCleanup(subfactor_d);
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
