#ifndef GCTA2_ASSOCIATION_SUMMARY_H
#define GCTA2_ASSOCIATION_SUMMARY_H

#include <istream>
#include <map>
#include <ostream>
#include <string>
#include <vector>

namespace AssociationSummary {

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

struct FrequencyMismatch {
    std::string SNP;
    std::string summary_A1;
    std::string summary_A2;
    double summary_A1_freq = 0.0;
    std::string geno_A1;
    std::string geno_A2;
    double geno_A1_freq = 0.0;
};

ParseResult parse(std::istream &input, const std::map<std::string, int> &genotypeNameMap,
                  bool GC);

void writeAlleleMismatches(std::ostream &output, const std::vector<AlleleMismatch> &records);
void writeFrequencyMismatches(std::ostream &output, const std::vector<FrequencyMismatch> &records);

}

#endif
