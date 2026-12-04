#pragma once

#include "analysis/grm/SparseGRM.h"

#include <Eigen/Dense>

#include <vector>

namespace he {
double regress(std::vector<double>& phenotype_products, std::vector<double>& relatedness_values, bool& is_sig);
double regress(std::vector<double>& phenotype_products, std::vector<double>& relatedness_values, bool& is_sig, double& pvalue);
double regress(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno, bool& is_sig);
double regress(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno, bool& is_sig, double& pvalue);
} // namespace he
