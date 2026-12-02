#pragma once

#include "analysis/grm/SparseGRM.h"

#include <Eigen/Dense>

#include <vector>

namespace HE {
double regress(std::vector<double>& phenotypeProducts, std::vector<double>& relatednessValues, bool& isSig);
double regress(std::vector<double>& phenotypeProducts, std::vector<double>& relatednessValues, bool& isSig, double& pvalue);
double regress(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno, bool& isSig);
double regress(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno, bool& isSig, double& pvalue);
} // namespace HE
