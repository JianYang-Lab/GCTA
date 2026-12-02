#ifndef GCTA2_ASSOCIATION_SUMMARY_H
#define GCTA2_ASSOCIATION_SUMMARY_H

#include <Eigen/Dense>

#include <functional>
#include <istream>
#include <map>
#include <ostream>
#include <string>
#include <vector>

namespace AssociationSummary {

template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

struct Row {
    std::string SNP;
    std::string A1;
    std::string A2;
    double freq = 0.0;
    double beta = 0.0;
    double se = 0.0;
    double p = 0.0;
    double N = 0.0;
};

struct ParseResult {
    std::vector<Row> rows;
    std::vector<double> Vp;
    std::vector<double> GC;
    int count = 0;
};

struct AlleleMismatch {
    std::string SNP;
    std::string A1;
    std::string A2;
    std::string RefA;
};

struct AlleleFilterResult {
    std::vector<Row> rows;
    std::vector<std::string> acceptedNames;
    std::vector<AlleleMismatch> mismatches;
};

struct FrequencyMismatch {
    std::string SNP;
    std::string summary_A1;
    std::string summary_A2;
    double summary_A1_freq = 0.0;
    std::string geno_A1;
    std::string geno_A2;
    double geno_A1_freq = 0.0;
};

struct FrequencyMatchResult {
    std::vector<std::string> acceptedNames;
    std::vector<int> acceptedRows;
    std::vector<FrequencyMismatch> mismatches;
};

template <typename Scalar>
struct Statistics {
    Vector<Scalar> freq;
    Vector<Scalar> beta;
    Vector<Scalar> se;
    Vector<Scalar> pval;
    Vector<Scalar> chisq;
    Vector<Scalar> N;
};

ParseResult parse(std::istream& input, const std::map<std::string, int>& genotypeNameMap,
                  bool GC);

AlleleFilterResult filterAlleles(
    const std::vector<Row>& input, const std::map<std::string, int>& genotypeNameMap,
    const std::vector<std::string>& snpNames, const std::vector<std::string>& allele1,
    const std::vector<std::string>& allele2);

FrequencyMatchResult matchFrequencies(
    const std::vector<Row>& rows, const std::vector<int>& include,
    const std::vector<std::string>& snpNames, const std::vector<std::string>& allele1,
    const std::vector<std::string>& allele2, std::vector<std::string>& refA,
    std::vector<std::string>& otherA, std::vector<double>& mu, double frequencyThreshold);

template <typename Scalar>
Statistics<Scalar> statistics(const std::vector<Row>& rows,
                              const std::vector<int>& acceptedRows, bool GC,
                              double GCVal,
                              const std::function<double(double)>& pvalue);

extern template Statistics<float> statistics<float>(
    const std::vector<Row>&, const std::vector<int>&, bool, double,
    const std::function<double(double)>&);
extern template Statistics<double> statistics<double>(
    const std::vector<Row>&, const std::vector<int>&, bool, double,
    const std::function<double(double)>&);

void writeAlleleMismatches(std::ostream& output, const std::vector<AlleleMismatch>& records);
void writeFrequencyMismatches(std::ostream& output, const std::vector<FrequencyMismatch>& records);

} // namespace AssociationSummary

#endif
