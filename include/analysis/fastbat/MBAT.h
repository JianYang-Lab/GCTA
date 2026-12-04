#pragma once

#include "analysis/fastbat/SBAT.h"

#include <Eigen/Dense>

#include <functional>
#include <iosfwd>
#include <string>
#include <vector>

namespace mbat {
struct AssociationResult {
    int eigenvalue_count_;
    double chisq_;
    double pvalue_;
};

struct SetResult {
    int count_;
    double fastbat_chisq_;
    double fastbat_pvalue_;
    int eigenvalue_count_;
    double mbat_chisq_;
    double mbat_pvalue_;
    double combined_pvalue_;
    double top_pvalue_;
    std::string top_name_;
    std::vector<int> subset_;
    bool multi_snp_;
};

struct SetOutputRecord {
    std::string name_;
    int count_;
    std::string top_name_;
    double top_pvalue_;
    int eigenvalue_count_;
    double mbat_chisq_;
    double combined_pvalue_;
    double mbat_pvalue_;
    double fastbat_chisq_;
    double fastbat_pvalue_;
};

struct GeneOutputRecord {
    std::string name_;
    int chromosome_;
    int start_;
    int end_;
    int count_;
    std::string snp_start_;
    std::string snp_end_;
    std::string top_name_;
    double top_pvalue_;
    int eigenvalue_count_;
    double mbat_chisq_;
    double combined_pvalue_;
    double mbat_pvalue_;
    double fastbat_chisq_;
    double fastbat_pvalue_;
};

void write_set_header(std::ostream& out, bool print_all);
void write_set_row(std::ostream& out, const SetOutputRecord& record, bool print_all);
void write_gene_header(std::ostream& out, bool print_all);
void write_gene_row(std::ostream& out, const GeneOutputRecord& record, bool print_all);
double combined_pvalue(double mbat_pvalue, double fastbat_pvalue);
void svd_decomposition(Eigen::MatrixXf& matrix, double proportion, int& eigenvalue_count,
                       Eigen::VectorXd& eigenvalues_used, Eigen::MatrixXd& vectors_used);
AssociationResult association(Eigen::MatrixXf& correlation, double proportion,
                              const Eigen::VectorXd& zscores);
AssociationResult singleton_association(double zscore);
SetResult evaluate_set(const std::vector<int>& indices, const std::vector<std::string>& snp_names,
                       const std::vector<double>& snp_pvalues, const std::vector<double>& beta,
                       const std::vector<double>& beta_se, const std::vector<double>& snp_chisq,
                       double gamma, double cutoff,
                       const std::function<sbat::Result(const std::vector<int>&)>& lambda_calculator);
} // namespace mbat
