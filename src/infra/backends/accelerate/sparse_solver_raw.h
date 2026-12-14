#pragma once

namespace infra {
namespace accelerate_sparse {

struct FactorHandle;
struct SymbolicHandle;

SymbolicHandle* analyze_ldlt_double(int dim, const long* col_starts, const int* row_indices);
void destroy_symbolic(SymbolicHandle* handle);
FactorHandle* factor_ldlt_double(int dim, const long* col_starts, const int* row_indices, const double* values);
FactorHandle* factor_ldlt_symbolic_double(const SymbolicHandle* symbolic, int dim, const long* col_starts,
                                          const int* row_indices, const double* values);
void extract_ldlt_diagonal_double(const FactorHandle* handle, int dim, double* diagonal);

FactorHandle* factor_double(int dim, const long* col_starts, const int* row_indices, const double* values);
void destroy_double(FactorHandle* handle);
void solve_double_matrix(const FactorHandle* handle, int dim, int num_cols, const double* rhs, int rhs_stride,
                         double* solution, int solution_stride);
void solve_double_vector(const FactorHandle* handle, int dim, const double* rhs, double* solution);

bool solve_oneshot_double(int dim, const long* col_starts, const int* row_indices, const double* values,
                          const double* rhs, double* solution);
bool solve_oneshot_float(int dim, const long* col_starts, const int* row_indices, const float* values,
                         const float* rhs, float* solution);

} // namespace accelerate_sparse
} // namespace infra
