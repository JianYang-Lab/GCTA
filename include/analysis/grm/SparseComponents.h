#pragma once

#include <Eigen/Sparse>

#include <vector>

// Sparse component matrices need Eigen's aligned allocator because their
// scalar array is aligned. Both the legacy and v2 sides must use this vector
// type; mixing std::allocator and Eigen::aligned_allocator gives the same
// mangled type different layouts.
template <typename Scalar>
using SparseComponentVector = std::vector<
    Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>,
    Eigen::aligned_allocator<Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>>>;

#ifdef SINGLE_PRECISION
using eigenSparseMat = Eigen::SparseMatrix<float, Eigen::ColMajor, long long>;
using eigenSparseMatVector = SparseComponentVector<float>;
#else
using eigenSparseMat = Eigen::SparseMatrix<double, Eigen::ColMajor, long long>;
using eigenSparseMatVector = SparseComponentVector<double>;
#endif
