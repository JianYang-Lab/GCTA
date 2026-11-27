#ifndef GCTA2_ASSOCIATION_SUMMARY_H
#define GCTA2_ASSOCIATION_SUMMARY_H

#include <istream>
#include <map>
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

ParseResult parse(std::istream &input, const std::map<std::string, int> &genotypeNameMap,
                  bool GC);

}

#endif
