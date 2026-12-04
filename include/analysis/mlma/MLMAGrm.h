#pragma once

#include <Eigen/Core>

#include <vector>

namespace mlma_grm {
void assemble(float* geno, float* grm, Eigen::MatrixXf& grm_n, std::vector<double>& sd,
              bool inbred, unsigned long num_indi, unsigned long num_snp);
}
