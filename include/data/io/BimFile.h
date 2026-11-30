#ifndef BIM_FILE_H
#define BIM_FILE_H

#include <istream>
#include <string>
#include <vector>

namespace BimFile {
    struct Records {
        std::vector<int> chromosomes;
        std::vector<std::string> snpNames;
        std::vector<double> geneticDistances;
        std::vector<int> positions;
        std::vector<std::string> allele1;
        std::vector<std::string> allele2;
    };

    // Reads chromosome, SNP ID, genetic distance, base position and both alleles
    // as a whitespace token stream, uppercasing alleles. Failed numeric
    // extractions keep the previous token semantics of the legacy reader.
    Records readTokenBim(std::istream &input);
}

#endif
