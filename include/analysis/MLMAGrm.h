#pragma once

#include <Eigen/Core>

#include <vector>

namespace MLMAGrm {
void assemble(float* geno, float* grm, Eigen::MatrixXf& grmN, std::vector<double>& sd,
              bool inbred, unsigned long num_indi, unsigned long num_snp);
}
