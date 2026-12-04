#include "analysis/mlma/MLMAGenotype.h"

#include "infra/Logger.h"

#include <cmath>
#include <ostream>
#include <string>
#include <vector>

void mlma_genotype::recode(float* genotypes, const std::vector<int>& keep, const std::vector<int>& include,
                           bool dosage_flag, std::vector<std::vector<float>>& geno_dose,
                           const std::vector<std::vector<bool>>& snp1, const std::vector<std::vector<bool>>& snp2,
                           const std::vector<std::string>& allele1, const std::vector<std::string>& ref_a) {
    LOGGER << "Recoding genotypes (individual major mode) ..." << std::endl;
    unsigned long i = 0, j = 0, num_indi = keep.size(), num_snp = include.size();

    #pragma omp parallel for private(j)
    for (i = 0; i < num_indi; i++) {
        if (dosage_flag) {
            for (j = 0; j < num_snp; j++) {
                if (geno_dose[keep[i]][include[j]] < 1e5) {
                    if (allele1[include[j]] == ref_a[include[j]]) genotypes[i * num_snp + j] = geno_dose[keep[i]][include[j]];
                    else genotypes[i * num_snp + j] = 2.0 - geno_dose[keep[i]][include[j]];
                } else genotypes[i * num_snp + j] = 1e6;
            }
            geno_dose[i].clear();
        } else {
            for (j = 0; j < include.size(); j++) {
                if (!snp1[include[j]][keep[i]] || snp2[include[j]][keep[i]]) {
                    if (allele1[include[j]] == ref_a[include[j]]) genotypes[i * num_snp + j] = snp1[include[j]][keep[i]] + snp2[include[j]][keep[i]];
                    else genotypes[i * num_snp + j] = 2.0 - (snp1[include[j]][keep[i]] + snp2[include[j]][keep[i]]);
                } else genotypes[i * num_snp + j] = 1e6;
            }
        }
    }
}

void mlma_genotype::standardize(float* genotypes, std::vector<double>& sd_snp, bool miss_with_mu,
                                const std::vector<int>& keep, const std::vector<int>& include,
                                const std::vector<double>& mu, bool dosage_flag) {
    unsigned long i = 0, j = 0, k = 0, num_indi = keep.size(), num_snp = include.size();
    sd_snp.clear();
    sd_snp.resize(num_snp);
    if (dosage_flag) {
        #pragma omp parallel for private(i)
        for (j = 0; j < num_snp; j++) {
            for (i = 0; i < num_indi; i++) {
                double centered_value = genotypes[i * num_snp + j] - mu[include[j]];
                sd_snp[j] += centered_value * centered_value;
            }
            sd_snp[j] /= (num_indi - 1.0);
        }
    } else {
        for (j = 0; j < num_snp; j++) sd_snp[j] = mu[include[j]] * (1.0 - 0.5 * mu[include[j]]);
    }
    for (j = 0; j < num_snp; j++) {
        if (fabs(sd_snp[j]) < 1.0e-50) sd_snp[j] = 0.0;
        else sd_snp[j] = sqrt(1.0 / sd_snp[j]);
    }

    #pragma omp parallel for private(j, k)
    for (i = 0; i < num_indi; i++) {
        for (j = 0; j < num_snp; j++) {
            k = i * num_snp + j;
            if (genotypes[k] < 1e5) {
                genotypes[k] -= mu[include[j]];
                genotypes[k] *= sd_snp[j];
            } else if (miss_with_mu) genotypes[k] = 0.0;
        }
    }
}
