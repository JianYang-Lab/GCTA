#pragma once

#include <string>
#include <vector>

namespace mlma_genotype {
void recode(float* genotypes, const std::vector<int>& keep, const std::vector<int>& include,
            bool dosage_flag, std::vector<std::vector<float>>& geno_dose,
            const std::vector<std::vector<bool>>& snp1, const std::vector<std::vector<bool>>& snp2,
            const std::vector<std::string>& allele1, const std::vector<std::string>& ref_a);

void standardize(float* genotypes, std::vector<double>& sd_snp, bool miss_with_mu,
                 const std::vector<int>& keep, const std::vector<int>& include,
                 const std::vector<double>& mu, bool dosage_flag);
} // namespace mlma_genotype
