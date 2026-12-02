#include "infra/cpu.h"

#include "analysis/MLMAGrm.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <ostream>
#include <vector>

void MLMAGrm::assemble(float* geno, float* grm, Eigen::MatrixXf& grmN, std::vector<double>& sd,
                       bool inbred, unsigned long n, unsigned long m) {
    unsigned long i = 0, j = 0, k = 0;
    LOGGER << "\nCalculating the genetic relationship matrix (GRM) ... " << std::endl;

    // count the number of missing genotypes
    std::vector<std::vector<int>> missPos(n);
    bool* X_bool = new bool[n * m];
    for (i = 0; i < n; i++) {
        for (j = 0; j < m; j++) {
            k = i * m + j;
            if (geno[k] < 1e5) X_bool[k] = true;
            else {
                geno[k] = 0.0;
                missPos[i].push_back(j);
                X_bool[k] = false;
            }
        }
    }

    // Calculate A_N matrix
    #pragma omp parallel for private(j, k)
    for (i = 0; i < n; i++) {
        for (j = 0; j <= i; j++) {
            int missJ = 0;
            for (k = 0; k < missPos[j].size(); k++) missJ += (int)X_bool[i * m + missPos[j][k]];
            grmN(i, j) = m - missPos[i].size() - missJ;
        }
    }

    // Calculate WW'
    cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasTrans, n, n, m, 1.0, geno, m, geno, m, 0.0, grm, n);

    // Calculate A matrix
    #pragma omp parallel for private(j)
    for (i = 0; i < n; i++) {
        for (j = 0; j <= i; j++) {
            if (grmN(i, j) > 0.0) grm[i * n + j] /= grmN(i, j);
            else grm[i * n + j] = 0.0;
        }
    }

    if (inbred) {
        #pragma omp parallel for private(j)
        for (i = 0; i < n; i++) {
            for (j = 0; j <= i; j++) grm[i * n + j] *= 0.5;
        }
    }

    for (j = 0; j < m; j++) {
        if (fabs(sd[j]) < 1.0e-50) sd[j] = 0.0;
        else sd[j] = 1.0 / sd[j];
    }
    #pragma omp parallel for private(j, k)
    for (i = 0; i < n; i++) {
        for (j = 0; j < m; j++) {
            k = i * m + j;
            if (geno[k] < 1e5) geno[k] *= sd[j];
            else geno[k] = 0.0;
        }
    }
    delete[] X_bool;
}
