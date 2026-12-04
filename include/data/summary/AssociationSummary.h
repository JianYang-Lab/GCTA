#pragma once

#include <Eigen/Dense>

#include <functional>
#include <istream>
#include <map>
#include <ostream>
#include <string>
#include <vector>

namespace association_summary {

template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

struct Row {
    std::string snp_;
    std::string a1_;
    std::string a2_;
    double freq_ = 0.0;
    double beta_ = 0.0;
    double se_ = 0.0;
    double pval_ = 0.0;
    double sample_size_ = 0.0;
};

struct ParseResult {
    std::vector<Row> rows_;
    std::vector<double> phenotypic_variance_;
    std::vector<double> gc_;
    int count_ = 0;
};

struct AlleleMismatch {
    std::string snp_;
    std::string a1_;
    std::string a2_;
    std::string ref_a_;
};

struct AlleleFilterResult {
    std::vector<Row> rows_;
    std::vector<std::string> accepted_names_;
    std::vector<AlleleMismatch> mismatches_;
};

struct FrequencyMismatch {
    std::string snp_;
    std::string summary_a1_;
    std::string summary_a2_;
    double summary_a1_freq_ = 0.0;
    std::string geno_a1_;
    std::string geno_a2_;
    double geno_a1_freq_ = 0.0;
};

struct FrequencyMatchResult {
    std::vector<std::string> accepted_names_;
    std::vector<int> accepted_rows_;
    std::vector<FrequencyMismatch> mismatches_;
};

template <typename Scalar>
struct Statistics {
    Vector<Scalar> freq_;
    Vector<Scalar> beta_;
    Vector<Scalar> se_;
    Vector<Scalar> pval_;
    Vector<Scalar> chisq_;
    Vector<Scalar> sample_size_;
};

ParseResult parse(std::istream& input, const std::map<std::string, int>& genotype_name_map,
                  bool gc);

AlleleFilterResult filter_alleles(
    const std::vector<Row>& input, const std::map<std::string, int>& genotype_name_map,
    const std::vector<std::string>& snp_names, const std::vector<std::string>& allele1,
    const std::vector<std::string>& allele2);

FrequencyMatchResult match_frequencies(
    const std::vector<Row>& rows, const std::vector<int>& include,
    const std::vector<std::string>& snp_names, const std::vector<std::string>& allele1,
    const std::vector<std::string>& allele2, std::vector<std::string>& ref_a,
    std::vector<std::string>& other_a, std::vector<double>& mu, double frequency_threshold);

template <typename Scalar>
Statistics<Scalar> statistics(const std::vector<Row>& rows,
                              const std::vector<int>& accepted_rows, bool gc,
                              double gc_val,
                              const std::function<double(double)>& pvalue);

extern template Statistics<float> statistics<float>(
    const std::vector<Row>&, const std::vector<int>&, bool, double,
    const std::function<double(double)>&);
extern template Statistics<double> statistics<double>(
    const std::vector<Row>&, const std::vector<int>&, bool, double,
    const std::function<double(double)>&);

void write_allele_mismatches(std::ostream& output, const std::vector<AlleleMismatch>& records);
void write_frequency_mismatches(std::ostream& output, const std::vector<FrequencyMismatch>& records);

} // namespace association_summary
