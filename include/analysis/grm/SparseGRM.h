#pragma once

#include <Eigen/Sparse>

#include <cstdint>
#include <string>
#include <vector>

using SpMat = Eigen::SparseMatrix<double, Eigen::ColMajor, long long>;

void readSparseGRM(
    const std::string& filename,
    SpMat& fam,
    const std::vector<std::string>& ids,
    std::vector<uint32_t>& remain_index);
