#pragma once

#include <Eigen/Dense>

#include <functional>
#include <iosfwd>
#include <string>
#include <vector>

namespace sbat {
struct Result {
    Eigen::MatrixXf correlation_;
    std::vector<int> subset_;
    int count_;
    Eigen::VectorXd eigenvalues_;
};

struct Segment {
    std::vector<int> indices_;
    int chromosome_;
    int start_;
    int end_;
};

struct Locus {
    std::string name_;
    int chromosome_;
    int position_;
};

struct GeneRegion {
    int chromosome_;
    int start_;
    int end_;
};

struct GeneAnnotation {
    std::vector<std::string> names_;
    std::vector<int> chromosomes_;
    std::vector<int> starts_;
    std::vector<int> ends_;
};

struct GeneMapping {
    std::string start_;
    std::string end_;
};

struct FastBATResult {
    double chisq_;
    double pvalue_;
};

struct SetResult {
    int count_;
    double chisq_;
    double pvalue_;
    double top_pvalue_;
    std::string top_name_;
    std::vector<int> subset_;
    bool multi_snp_;
};

struct SetRecord {
    std::string name_;
    int count_;
    double chisq_;
    double pvalue_;
    double top_pvalue_;
    std::string top_name_;
};

struct GeneRecord {
    std::string name_;
    int chromosome_;
    int start_;
    int end_;
    int count_;
    std::string snp_start_;
    std::string snp_end_;
    double chisq_;
    double pvalue_;
    double top_pvalue_;
    std::string top_name_;
};

struct SegmentRecord {
    int chromosome_;
    int start_;
    int end_;
    int count_;
    double chisq_;
    double pvalue_;
    double top_pvalue_;
    std::string top_name_;
};

struct RetainedSubset {
    std::string label_;
    std::vector<std::string> snp_names_;
};

GeneAnnotation read_gene_annotation(const std::string& filename);
void write_fast_bat(std::ostream& out, const std::vector<SetRecord>& records);
void write_gene_fast_bat(std::ostream& out, const std::vector<GeneRecord>& records);
void write_segment_fast_bat(std::ostream& out, const std::vector<SegmentRecord>& records);
void write_retained_subset(std::ostream& out, const RetainedSubset& subset);

std::vector<int> remove_correlated(const Eigen::MatrixXf& correlation, double cutoff);
Result calculate_lambda(const Eigen::MatrixXf& genotypes, double cutoff);
FastBATResult evaluate_fast_bat(const std::vector<double>& chisq, double initial_chisq, double cutoff,
                                const Result& lambda);
SetResult evaluate_set(const std::vector<int>& indices, const std::vector<std::string>& snp_names,
                       const std::vector<double>& snp_pvalues, const std::vector<double>& snp_chisq,
                       double cutoff, const std::function<Result(const std::vector<int>&)>& lambda_calculator);
std::vector<GeneMapping> map_genes(const std::vector<Locus>& snps, const std::vector<GeneRegion>& genes,
                                   int window);
std::vector<Segment> make_segments(const std::vector<int>& include, const std::vector<int>& chromosomes,
                                   const std::vector<int>& positions, int segment_size);
} // namespace sbat
