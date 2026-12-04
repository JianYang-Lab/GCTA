#pragma once

#include <string>
#include <vector>

namespace MLMAGenotype {
void recode(float* genotypes, const std::vector<int>& keep, const std::vector<int>& include,
            bool dosageFlag, std::vector<std::vector<float>>& genoDose,
            const std::vector<std::vector<bool>>& snp1, const std::vector<std::vector<bool>>& snp2,
            const std::vector<std::string>& allele1, const std::vector<std::string>& refA);

void standardize(float* genotypes, std::vector<double>& sd_snp, bool missWithMu,
                 const std::vector<int>& keep, const std::vector<int>& include,
                 const std::vector<double>& mu, bool dosageFlag);
} // namespace MLMAGenotype
