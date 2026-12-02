#include "analysis/MLMAGenotype.h"

#include "infra/Logger.h"

#include <cmath>
#include <ostream>
#include <string>
#include <vector>

void MLMAGenotype::recode(float* X, const std::vector<int>& keep, const std::vector<int>& include,
                          bool dosageFlag, std::vector<std::vector<float>>& genoDose,
                          const std::vector<std::vector<bool>>& snp1, const std::vector<std::vector<bool>>& snp2,
                          const std::vector<std::string>& allele1, const std::vector<std::string>& refA) {
    LOGGER << "Recoding genotypes (individual major mode) ..." << std::endl;
    unsigned long i = 0, j = 0, n = keep.size(), m = include.size();

    #pragma omp parallel for private(j)
    for (i = 0; i < n; i++) {
        if (dosageFlag) {
            for (j = 0; j < m; j++) {
                if (genoDose[keep[i]][include[j]] < 1e5) {
                    if (allele1[include[j]] == refA[include[j]]) X[i * m + j] = genoDose[keep[i]][include[j]];
                    else X[i * m + j] = 2.0 - genoDose[keep[i]][include[j]];
                } else X[i * m + j] = 1e6;
            }
            genoDose[i].clear();
        } else {
            for (j = 0; j < include.size(); j++) {
                if (!snp1[include[j]][keep[i]] || snp2[include[j]][keep[i]]) {
                    if (allele1[include[j]] == refA[include[j]]) X[i * m + j] = snp1[include[j]][keep[i]] + snp2[include[j]][keep[i]];
                    else X[i * m + j] = 2.0 - (snp1[include[j]][keep[i]] + snp2[include[j]][keep[i]]);
                } else X[i * m + j] = 1e6;
            }
        }
    }
}

void MLMAGenotype::standardize(float* X, std::vector<double>& sd_SNP, bool missWithMu,
                               const std::vector<int>& keep, const std::vector<int>& include,
                               const std::vector<double>& mu, bool dosageFlag) {
    unsigned long i = 0, j = 0, k = 0, n = keep.size(), m = include.size();
    sd_SNP.clear();
    sd_SNP.resize(m);
    if (dosageFlag) {
        #pragma omp parallel for private(i)
        for (j = 0; j < m; j++) {
            for (i = 0; i < n; i++) {
                double d_buf = X[i * m + j] - mu[include[j]];
                sd_SNP[j] += d_buf * d_buf;
            }
            sd_SNP[j] /= (n - 1.0);
        }
    } else {
        for (j = 0; j < m; j++) sd_SNP[j] = mu[include[j]] * (1.0 - 0.5 * mu[include[j]]);
    }
    for (j = 0; j < m; j++) {
        if (fabs(sd_SNP[j]) < 1.0e-50) sd_SNP[j] = 0.0;
        else sd_SNP[j] = sqrt(1.0 / sd_SNP[j]);
    }

    #pragma omp parallel for private(j, k)
    for (i = 0; i < n; i++) {
        for (j = 0; j < m; j++) {
            k = i * m + j;
            if (X[k] < 1e5) {
                X[k] -= mu[include[j]];
                X[k] *= sd_SNP[j];
            } else if (missWithMu) X[k] = 0.0;
        }
    }
}
