#include "data/GenotypeMatrix.h"

#include <cmath>

namespace GenotypeMatrix {
    bool make(const Input &input, Eigen::MatrixXf &X) {
        bool have_mis = false;
        const unsigned long n = input.keep.size(), m = input.include.size();

        X.resize(0, 0);
        X.resize(n, m);
        #pragma omp parallel for
        for (unsigned long i = 0; i < n; i++) {
            if (input.dosage) {
                for (unsigned long j = 0; j < m; j++) {
                    const int marker = input.include[j];
                    if (input.genoDose[input.keep[i]][marker] < 1e5) {
                        if (input.allele1[marker] == input.refA[marker]) X(i, j) = input.genoDose[input.keep[i]][marker];
                        else X(i, j) = 2.0 - input.genoDose[input.keep[i]][marker];
                    } else {
                        X(i, j) = 1e6;
                        have_mis = true;
                    }
                }
                input.genoDose[i].clear();
            } else {
                for (unsigned long j = 0; j < m; j++) {
                    const int marker = input.include[j];
                    const int sample = input.keep[i];
                    if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                        if (input.allele1[marker] == input.refA[marker]) X(i, j) = input.snp1[marker][sample] + input.snp2[marker][sample];
                        else X(i, j) = 2.0 - (input.snp1[marker][sample] + input.snp2[marker][sample]);
                    } else {
                        X(i, j) = 1e6;
                        have_mis = true;
                    }
                }
            }
        }
        return have_mis;
    }

    bool makeDominance(const Input &input, Eigen::MatrixXf &X) {
        bool have_mis = false;
        const unsigned long n = input.keep.size(), m = input.include.size();

        X.resize(0, 0);
        X.resize(n, m);
        #pragma omp parallel for
        for (unsigned long i = 0; i < n; i++) {
            if (input.dosage) {
                for (unsigned long j = 0; j < m; j++) {
                    const int marker = input.include[j];
                    if (input.genoDose[input.keep[i]][marker] < 1e5) {
                        if (input.allele1[marker] == input.refA[marker]) X(i, j) = input.genoDose[input.keep[i]][marker];
                        else X(i, j) = 2.0 - input.genoDose[input.keep[i]][marker];
                        if (X(i, j) < 0.5) X(i, j) = 0.0;
                        else if (X(i, j) < 1.5) X(i, j) = input.mu[marker];
                        else X(i, j) = 2.0 * input.mu[marker] - 2.0;
                    } else {
                        X(i, j) = 1e6;
                        have_mis = true;
                    }
                }
                input.genoDose[i].clear();
            } else {
                for (unsigned long j = 0; j < m; j++) {
                    const int marker = input.include[j];
                    const int sample = input.keep[i];
                    if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                        if (input.allele1[marker] == input.refA[marker]) X(i, j) = input.snp1[marker][sample] + input.snp2[marker][sample];
                        else X(i, j) = 2.0 - (input.snp1[marker][sample] + input.snp2[marker][sample]);
                        if (X(i, j) < 0.5) X(i, j) = 0.0;
                        else if (X(i, j) < 1.5) X(i, j) = input.mu[marker];
                        else X(i, j) = 2.0 * input.mu[marker] - 2.0;
                    } else {
                        X(i, j) = 1e6;
                        have_mis = true;
                    }
                }
            }
        }
        return have_mis;
    }

    void standardize(const Input &input, Eigen::MatrixXf &X,
                     Eigen::VectorXd &sd_SNP, bool miss_with_mu, bool divid_by_std) {
        const unsigned long n = input.keep.size(), m = input.include.size();
        sd_SNP.resize(m);
        if (input.dosage) {
            for (unsigned long j = 0; j < m; j++) {
                sd_SNP[j] = (X.col(j) - Eigen::VectorXf::Constant(n, input.mu[input.include[j]])).squaredNorm() / (n - 1.0);
            }
        } else {
            for (unsigned long j = 0; j < m; j++) {
                sd_SNP[j] = input.mu[input.include[j]] * (1.0 - 0.5 * input.mu[input.include[j]]);
            }
        }
        if (divid_by_std) {
            for (unsigned long j = 0; j < m; j++) {
                if (std::fabs(sd_SNP[j]) < 1.0e-50) sd_SNP[j] = 0.0;
                else sd_SNP[j] = std::sqrt(1.0 / sd_SNP[j]);
            }
        }

        #pragma omp parallel for
        for (unsigned long i = 0; i < n; i++) {
            for (unsigned long j = 0; j < m; j++) {
                if (X(i, j) < 1e5) {
                    X(i, j) -= input.mu[input.include[j]];
                    if (divid_by_std) X(i, j) *= sd_SNP[j];
                } else if (miss_with_mu) {
                    X(i, j) = 0.0;
                }
            }
        }
    }

    void scaleXchr(const Input &input, Eigen::MatrixXf &X, bool miss_with_mu) {
        const double f_buf = std::sqrt(0.5);
        const unsigned long n = input.keep.size(), m = input.include.size();
        #pragma omp parallel for
        for (unsigned long i = 0; i < n; i++) {
            if (input.sex[input.keep[i]] == 1) {
                for (unsigned long j = 0; j < m; j++) {
                    if (X(i, j) < 1e5) X(i, j) *= f_buf;
                    else if (miss_with_mu) X(i, j) = 0.0;
                }
            }
        }
    }

    void standardizeDominance(const Input &input, Eigen::MatrixXf &X,
                              Eigen::VectorXd &sd_SNP, bool miss_with_mu, bool divid_by_std) {
        const unsigned long n = input.keep.size(), m = input.include.size();
        sd_SNP.resize(m);
        if (input.dosage) {
            #pragma omp parallel for
            for (unsigned long j = 0; j < m; j++) {
                for (unsigned long i = 0; i < n; i++) {
                    const double d_buf = X(i, j) - input.mu[input.include[j]];
                    sd_SNP[j] += d_buf * d_buf;
                }
                sd_SNP[j] /= (n - 1.0);
            }
        } else {
            for (unsigned long j = 0; j < m; j++) {
                sd_SNP[j] = input.mu[input.include[j]] * (1.0 - 0.5 * input.mu[input.include[j]]);
            }
        }
        if (divid_by_std) {
            for (unsigned long j = 0; j < m; j++) {
                if (std::fabs(sd_SNP[j]) < 1.0e-50) sd_SNP[j] = 0.0;
                else sd_SNP[j] = 1.0 / sd_SNP[j];
            }
        } else {
            for (unsigned long j = 0; j < m; j++) sd_SNP[j] = sd_SNP[j] * sd_SNP[j];
        }
        std::vector<double> psq(m);
        for (unsigned long j = 0; j < m; j++) {
            psq[j] = 0.5 * input.mu[input.include[j]] * input.mu[input.include[j]];
        }

        #pragma omp parallel for
        for (unsigned long i = 0; i < n; i++) {
            for (unsigned long j = 0; j < m; j++) {
                if (X(i, j) < 1e5) {
                    X(i, j) -= psq[j];
                    if (divid_by_std) X(i, j) *= sd_SNP[j];
                } else if (miss_with_mu) {
                    X(i, j) = 0.0;
                }
            }
        }
    }

    bool makeSubset(const Input &input, const std::vector<int> &snpIndices,
                    bool dividByStd, Eigen::MatrixXf &X) {
        if (snpIndices.empty()) return false;
        const int n = input.keep.size(), m = snpIndices.size();

        X.resize(n, m);
        #pragma omp parallel for
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < m; j++) {
                const int k = input.include[snpIndices[j]];
                const int sample = input.keep[i];
                if (!input.snp1[k][sample] || input.snp2[k][sample]) {
                    if (input.allele1[k] == input.refA[k]) X(i, j) = input.snp1[k][sample] + input.snp2[k][sample];
                    else X(i, j) = 2.0 - (input.snp1[k][sample] + input.snp2[k][sample]);
                    X(i, j) -= input.mu[k];
                } else {
                    X(i, j) = 0.0;
                }
            }
        }

        if (dividByStd) {
            std::vector<double> sd_SNP(m);
            for (int j = 0; j < m; j++) {
                const int k = input.include[snpIndices[j]];
                sd_SNP[j] = input.mu[k] * (1.0 - 0.5 * input.mu[k]);
                if (std::fabs(sd_SNP[j]) < 1.0e-50) sd_SNP[j] = 0.0;
                else sd_SNP[j] = std::sqrt(1.0 / sd_SNP[j]);
            }
            for (int j = 0; j < m; j++) X.col(j) = X.col(j).array() * sd_SNP[j];
        }
        return true;
    }

    bool makeDominanceSubset(const Input &input, const std::vector<int> &snpIndices,
                             bool dividByStd, Eigen::MatrixXf &X) {
        if (snpIndices.empty()) return false;
        const int n = input.keep.size(), m = snpIndices.size();

        X.resize(n, m);
        #pragma omp parallel for
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < m; j++) {
                const int k = input.include[snpIndices[j]];
                const int sample = input.keep[i];
                if (!input.snp1[k][sample] || input.snp2[k][sample]) {
                    if (input.allele1[k] == input.refA[k]) X(i, j) = input.snp1[k][sample] + input.snp2[k][sample];
                    else X(i, j) = 2.0 - (input.snp1[k][sample] + input.snp2[k][sample]);
                    if (X(i, j) < 0.5) X(i, j) = 0.0;
                    else if (X(i, j) < 1.5) X(i, j) = input.mu[k];
                    else X(i, j) = 2.0 * input.mu[k] - 2.0;
                    X(i, j) -= 0.5 * input.mu[k] * input.mu[k];
                } else {
                    X(i, j) = 0.0;
                }
            }
        }

        if (dividByStd) {
            std::vector<double> sd_SNP(m);
            for (int j = 0; j < m; j++) {
                const int k = input.include[snpIndices[j]];
                sd_SNP[j] = input.mu[k] * (1.0 - 0.5 * input.mu[k]);
                if (std::fabs(sd_SNP[j]) < 1.0e-50) sd_SNP[j] = 0.0;
                else sd_SNP[j] = 1.0 / sd_SNP[j];
            }
            for (int j = 0; j < m; j++) X.col(j) = X.col(j).array() * sd_SNP[j];
        }
        return true;
    }
}
