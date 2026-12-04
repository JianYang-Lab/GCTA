#include "infra/numeric_backend.h"

#include "analysis/mlma/MLMAGrm.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <ostream>
#include <vector>

void mlma_grm::assemble(float* geno, float* grm, Eigen::MatrixXf& grm_n, std::vector<double>& sd,
                        bool inbred, unsigned long num_indi, unsigned long num_snp) {
    unsigned long i = 0, j = 0, k = 0;
    LOGGER << "\nCalculating the genetic relationship matrix (GRM) ... " << std::endl;

    // count the number of missing genotypes
    std::vector<std::vector<int>> miss_pos(num_indi);
    auto* x_bool = new bool[num_indi * num_snp];
    for (i = 0; i < num_indi; i++) {
        for (j = 0; j < num_snp; j++) {
            k = i * num_snp + j;
            if (geno[k] < 1e5) x_bool[k] = true;
            else {
                geno[k] = 0.0;
                miss_pos[i].push_back(j);
                x_bool[k] = false;
            }
        }
    }

    // Calculate A_N matrix
    #pragma omp parallel for private(j, k)
    for (i = 0; i < num_indi; i++) {
        for (j = 0; j <= i; j++) {
            int miss_j = 0;
            for (k = 0; k < miss_pos[j].size(); k++) miss_j += (int)x_bool[i * num_snp + miss_pos[j][k]];
            grm_n(i, j) = num_snp - miss_pos[i].size() - miss_j;
        }
    }

    // Calculate WW'
    cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasTrans, num_indi, num_indi, num_snp, 1.0, geno, num_snp, geno, num_snp, 0.0, grm, num_indi);

    // Calculate A matrix
    #pragma omp parallel for private(j)
    for (i = 0; i < num_indi; i++) {
        for (j = 0; j <= i; j++) {
            if (grm_n(i, j) > 0.0) grm[i * num_indi + j] /= grm_n(i, j);
            else grm[i * num_indi + j] = 0.0;
        }
    }

    if (inbred) {
        #pragma omp parallel for private(j)
        for (i = 0; i < num_indi; i++) {
            for (j = 0; j <= i; j++) grm[i * num_indi + j] *= 0.5;
        }
    }

    for (j = 0; j < num_snp; j++) {
        if (fabs(sd[j]) < 1.0e-50) sd[j] = 0.0;
        else sd[j] = 1.0 / sd[j];
    }
    #pragma omp parallel for private(j, k)
    for (i = 0; i < num_indi; i++) {
        for (j = 0; j < num_snp; j++) {
            k = i * num_snp + j;
            if (geno[k] < 1e5) geno[k] *= sd[j];
            else geno[k] = 0.0;
        }
    }
    delete[] x_bool;
}
