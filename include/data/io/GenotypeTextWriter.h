#ifndef GENOTYPE_TEXT_WRITER_H
#define GENOTYPE_TEXT_WRITER_H

#include <string>
#include <vector>

namespace GenotypeTextWriter {
    struct Input {
        const std::vector<int> &include;
        const std::vector<int> &keep;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        const std::vector<std::vector<float>> &dosage;
        const std::vector<std::string> &familyIds;
        const std::vector<std::string> &individualIds;
        const std::vector<std::string> &snpNames;
        const std::vector<std::string> &firstAlleles;
        const std::vector<std::string> &referenceAlleles;
        const std::vector<double> &mu;
        bool dosageMode;
    };

    void writeXMat(bool missWithMu, bool standardize, const Input &input,
                   const std::string &outputPrefix);
    void writeFrequencies(const Input &input, const std::string &outputPrefix);
}

#endif
