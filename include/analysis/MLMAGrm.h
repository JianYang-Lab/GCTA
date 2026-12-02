#ifndef MLMAGRM_H
#define MLMAGRM_H

#include <Eigen/Core>

#include <vector>

namespace MLMAGrm {
void assemble(float* geno, float* grm, Eigen::MatrixXf& grmN, std::vector<double>& sd,
              bool inbred, unsigned long n, unsigned long m);
}

#endif
