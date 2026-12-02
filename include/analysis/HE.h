#ifndef GCTA2_ANALYSIS_HE_H
#define GCTA2_ANALYSIS_HE_H

#include "data/io/SparseGRM.h"

#include <Eigen/Dense>

#include <vector>

namespace HE {
double regress(std::vector<double>& Zij, std::vector<double>& Aij, bool& isSig);
double regress(std::vector<double>& Zij, std::vector<double>& Aij, bool& isSig, double& pvalue);
double regress(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno, bool& isSig);
double regress(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno, bool& isSig, double& pvalue);
} // namespace HE

#endif
