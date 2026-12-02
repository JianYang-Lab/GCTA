#include "individual/GenotypeMatrix.h"

#include <Eigen/Dense>

#include <cmath>
#include <vector>

namespace GenotypeMatrix {
bool make(const Input& input, Eigen::MatrixXf& genotypes) {
    bool have_mis = false;
    const unsigned long num_samples = input.keep.size(), num_markers = input.include.size();

    genotypes.resize(0, 0);
    genotypes.resize(num_samples, num_markers);
    #pragma omp parallel for
    for (unsigned long i = 0; i < num_samples; i++) {
        if (input.dosage) {
            for (unsigned long j = 0; j < num_markers; j++) {
                const int marker = input.include[j];
                if (input.genoDose[input.keep[i]][marker] < 1e5) {
                    if (input.allele1[marker] == input.refA[marker]) genotypes(i, j) = input.genoDose[input.keep[i]][marker];
                    else genotypes(i, j) = 2.0 - input.genoDose[input.keep[i]][marker];
                } else {
                    genotypes(i, j) = 1e6;
                    have_mis = true;
                }
            }
            input.genoDose[i].clear();
        } else {
            for (unsigned long j = 0; j < num_markers; j++) {
                const int marker = input.include[j];
                const int sample = input.keep[i];
                if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                    if (input.allele1[marker] == input.refA[marker]) genotypes(i, j) = input.snp1[marker][sample] + input.snp2[marker][sample];
                    else genotypes(i, j) = 2.0 - (input.snp1[marker][sample] + input.snp2[marker][sample]);
                } else {
                    genotypes(i, j) = 1e6;
                    have_mis = true;
                }
            }
        }
    }
    return have_mis;
}

bool makeDominance(const Input& input, Eigen::MatrixXf& genotypes) {
    bool have_mis = false;
    const unsigned long num_samples = input.keep.size(), num_markers = input.include.size();

    genotypes.resize(0, 0);
    genotypes.resize(num_samples, num_markers);
    #pragma omp parallel for
    for (unsigned long i = 0; i < num_samples; i++) {
        if (input.dosage) {
            for (unsigned long j = 0; j < num_markers; j++) {
                const int marker = input.include[j];
                if (input.genoDose[input.keep[i]][marker] < 1e5) {
                    if (input.allele1[marker] == input.refA[marker]) genotypes(i, j) = input.genoDose[input.keep[i]][marker];
                    else genotypes(i, j) = 2.0 - input.genoDose[input.keep[i]][marker];
                    if (genotypes(i, j) < 0.5) genotypes(i, j) = 0.0;
                    else if (genotypes(i, j) < 1.5) genotypes(i, j) = input.mu[marker];
                    else genotypes(i, j) = 2.0 * input.mu[marker] - 2.0;
                } else {
                    genotypes(i, j) = 1e6;
                    have_mis = true;
                }
            }
            input.genoDose[i].clear();
        } else {
            for (unsigned long j = 0; j < num_markers; j++) {
                const int marker = input.include[j];
                const int sample = input.keep[i];
                if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                    if (input.allele1[marker] == input.refA[marker]) genotypes(i, j) = input.snp1[marker][sample] + input.snp2[marker][sample];
                    else genotypes(i, j) = 2.0 - (input.snp1[marker][sample] + input.snp2[marker][sample]);
                    if (genotypes(i, j) < 0.5) genotypes(i, j) = 0.0;
                    else if (genotypes(i, j) < 1.5) genotypes(i, j) = input.mu[marker];
                    else genotypes(i, j) = 2.0 * input.mu[marker] - 2.0;
                } else {
                    genotypes(i, j) = 1e6;
                    have_mis = true;
                }
            }
        }
    }
    return have_mis;
}

void standardize(const Input& input, Eigen::MatrixXf& genotypes,
                 Eigen::VectorXd& sd_SNP, bool miss_with_mu, bool divid_by_std) {
    const unsigned long num_samples = input.keep.size(), num_markers = input.include.size();
    sd_SNP.resize(num_markers);
    if (input.dosage) {
        for (unsigned long j = 0; j < num_markers; j++) {
            sd_SNP[j] = (genotypes.col(j) - Eigen::VectorXf::Constant(num_samples, input.mu[input.include[j]])).squaredNorm() / (num_samples - 1.0);
        }
    } else {
        for (unsigned long j = 0; j < num_markers; j++) {
            sd_SNP[j] = input.mu[input.include[j]] * (1.0 - 0.5 * input.mu[input.include[j]]);
        }
    }
    if (divid_by_std) {
        for (unsigned long j = 0; j < num_markers; j++) {
            if (std::fabs(sd_SNP[j]) < 1.0e-50) sd_SNP[j] = 0.0;
            else sd_SNP[j] = std::sqrt(1.0 / sd_SNP[j]);
        }
    }

    #pragma omp parallel for
    for (unsigned long i = 0; i < num_samples; i++) {
        for (unsigned long j = 0; j < num_markers; j++) {
            if (genotypes(i, j) < 1e5) {
                genotypes(i, j) -= input.mu[input.include[j]];
                if (divid_by_std) genotypes(i, j) *= sd_SNP[j];
            } else if (miss_with_mu) {
                genotypes(i, j) = 0.0;
            }
        }
    }
}

void scaleXchr(const Input& input, Eigen::MatrixXf& genotypes, bool miss_with_mu) {
    const double male_scale = std::sqrt(0.5);
    const unsigned long num_samples = input.keep.size(), num_markers = input.include.size();
    #pragma omp parallel for
    for (unsigned long i = 0; i < num_samples; i++) {
        if (input.sex[input.keep[i]] == 1) {
            for (unsigned long j = 0; j < num_markers; j++) {
                if (genotypes(i, j) < 1e5) genotypes(i, j) *= male_scale;
                else if (miss_with_mu) genotypes(i, j) = 0.0;
            }
        }
    }
}

void standardizeDominance(const Input& input, Eigen::MatrixXf& genotypes,
                          Eigen::VectorXd& sd_SNP, bool miss_with_mu, bool divid_by_std) {
    const unsigned long num_samples = input.keep.size(), num_markers = input.include.size();
    sd_SNP.resize(num_markers);
    if (input.dosage) {
        #pragma omp parallel for
        for (unsigned long j = 0; j < num_markers; j++) {
            for (unsigned long i = 0; i < num_samples; i++) {
                const double centered_value = genotypes(i, j) - input.mu[input.include[j]];
                sd_SNP[j] += centered_value * centered_value;
            }
            sd_SNP[j] /= (num_samples - 1.0);
        }
    } else {
        for (unsigned long j = 0; j < num_markers; j++) {
            sd_SNP[j] = input.mu[input.include[j]] * (1.0 - 0.5 * input.mu[input.include[j]]);
        }
    }
    if (divid_by_std) {
        for (unsigned long j = 0; j < num_markers; j++) {
            if (std::fabs(sd_SNP[j]) < 1.0e-50) sd_SNP[j] = 0.0;
            else sd_SNP[j] = 1.0 / sd_SNP[j];
        }
    } else {
        for (unsigned long j = 0; j < num_markers; j++) sd_SNP[j] = sd_SNP[j] * sd_SNP[j];
    }
    std::vector<double> psq(num_markers);
    for (unsigned long j = 0; j < num_markers; j++) {
        psq[j] = 0.5 * input.mu[input.include[j]] * input.mu[input.include[j]];
    }

    #pragma omp parallel for
    for (unsigned long i = 0; i < num_samples; i++) {
        for (unsigned long j = 0; j < num_markers; j++) {
            if (genotypes(i, j) < 1e5) {
                genotypes(i, j) -= psq[j];
                if (divid_by_std) genotypes(i, j) *= sd_SNP[j];
            } else if (miss_with_mu) {
                genotypes(i, j) = 0.0;
            }
        }
    }
}

bool makeSubset(const Input& input, const std::vector<int>& snpIndices,
                bool dividByStd, Eigen::MatrixXf& genotypes) {
    if (snpIndices.empty()) return false;
    const int num_samples = input.keep.size(), num_markers = snpIndices.size();

    genotypes.resize(num_samples, num_markers);
    #pragma omp parallel for
    for (int i = 0; i < num_samples; i++) {
        for (int j = 0; j < num_markers; j++) {
            const int markerIndex = input.include[snpIndices[j]];
            const int sample = input.keep[i];
            if (!input.snp1[markerIndex][sample] || input.snp2[markerIndex][sample]) {
                if (input.allele1[markerIndex] == input.refA[markerIndex]) genotypes(i, j) = input.snp1[markerIndex][sample] + input.snp2[markerIndex][sample];
                else genotypes(i, j) = 2.0 - (input.snp1[markerIndex][sample] + input.snp2[markerIndex][sample]);
                genotypes(i, j) -= input.mu[markerIndex];
            } else {
                genotypes(i, j) = 0.0;
            }
        }
    }

    if (dividByStd) {
        std::vector<double> sd_SNP(num_markers);
        for (int j = 0; j < num_markers; j++) {
            const int markerIndex = input.include[snpIndices[j]];
            sd_SNP[j] = input.mu[markerIndex] * (1.0 - 0.5 * input.mu[markerIndex]);
            if (std::fabs(sd_SNP[j]) < 1.0e-50) sd_SNP[j] = 0.0;
            else sd_SNP[j] = std::sqrt(1.0 / sd_SNP[j]);
        }
        for (int j = 0; j < num_markers; j++) genotypes.col(j) = genotypes.col(j).array() * sd_SNP[j];
    }
    return true;
}

bool makeDominanceSubset(const Input& input, const std::vector<int>& snpIndices,
                         bool dividByStd, Eigen::MatrixXf& genotypes) {
    if (snpIndices.empty()) return false;
    const int num_samples = input.keep.size(), num_markers = snpIndices.size();

    genotypes.resize(num_samples, num_markers);
    #pragma omp parallel for
    for (int i = 0; i < num_samples; i++) {
        for (int j = 0; j < num_markers; j++) {
            const int markerIndex = input.include[snpIndices[j]];
            const int sample = input.keep[i];
            if (!input.snp1[markerIndex][sample] || input.snp2[markerIndex][sample]) {
                if (input.allele1[markerIndex] == input.refA[markerIndex]) genotypes(i, j) = input.snp1[markerIndex][sample] + input.snp2[markerIndex][sample];
                else genotypes(i, j) = 2.0 - (input.snp1[markerIndex][sample] + input.snp2[markerIndex][sample]);
                if (genotypes(i, j) < 0.5) genotypes(i, j) = 0.0;
                else if (genotypes(i, j) < 1.5) genotypes(i, j) = input.mu[markerIndex];
                else genotypes(i, j) = 2.0 * input.mu[markerIndex] - 2.0;
                genotypes(i, j) -= 0.5 * input.mu[markerIndex] * input.mu[markerIndex];
            } else {
                genotypes(i, j) = 0.0;
            }
        }
    }

    if (dividByStd) {
        std::vector<double> sd_SNP(num_markers);
        for (int j = 0; j < num_markers; j++) {
            const int markerIndex = input.include[snpIndices[j]];
            sd_SNP[j] = input.mu[markerIndex] * (1.0 - 0.5 * input.mu[markerIndex]);
            if (std::fabs(sd_SNP[j]) < 1.0e-50) sd_SNP[j] = 0.0;
            else sd_SNP[j] = 1.0 / sd_SNP[j];
        }
        for (int j = 0; j < num_markers; j++) genotypes.col(j) = genotypes.col(j).array() * sd_SNP[j];
    }
    return true;
}
} // namespace GenotypeMatrix
