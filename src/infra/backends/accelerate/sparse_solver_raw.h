#pragma once

namespace infra {
namespace accelerate_sparse {

struct FactorHandle;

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
