#ifndef MLMAGENOTYPE_H
#define MLMAGENOTYPE_H

#include <string>
#include <vector>

namespace MLMAGenotype {
void recode(float* X, const std::vector<int>& keep, const std::vector<int>& include,
            bool dosageFlag, std::vector<std::vector<float>>& genoDose,
            const std::vector<std::vector<bool>>& snp1, const std::vector<std::vector<bool>>& snp2,
            const std::vector<std::string>& allele1, const std::vector<std::string>& refA);

void standardize(float* X, std::vector<double>& sd_SNP, bool missWithMu,
                 const std::vector<int>& keep, const std::vector<int>& include,
                 const std::vector<double>& mu, bool dosageFlag);
} // namespace MLMAGenotype

#endif
