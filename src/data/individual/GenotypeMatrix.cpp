#include "data/individual/GenotypeMatrix.h"

#include <Eigen/Dense>

#include <cmath>
#include <vector>

namespace genotype_matrix {
namespace {

// Whether each marker's counted allele is the reference allele. The check
// depends on the marker alone, so evaluate it once per marker instead of
// once per sample inside the OpenMP loops below.
std::vector<char> reference_matches(const Input& input) {
    std::vector<char> matches(input.allele1_.size());
    for (std::size_t marker = 0; marker < matches.size(); marker++) {
        matches[marker] = marker < input.ref_a_.size() && input.allele1_[marker] == input.ref_a_[marker];
    }
    return matches;
}

} // namespace

bool make(const Input& input, Eigen::MatrixXf& genotypes) {
    bool have_mis = false;
    const unsigned long num_samples = input.keep_.size(), num_markers = input.include_.size();
    const std::vector<char> matches = reference_matches(input);

    genotypes.resize(0, 0);
    genotypes.resize(num_samples, num_markers);
    #pragma omp parallel for
    for (unsigned long i = 0; i < num_samples; i++) {
        if (input.dosage_) {
            for (unsigned long j = 0; j < num_markers; j++) {
                const int marker = input.include_[j];
                if (input.geno_dose_[input.keep_[i]][marker] < 1e5) {
                    if (matches[marker]) genotypes(i, j) = input.geno_dose_[input.keep_[i]][marker];
                    else genotypes(i, j) = 2.0 - input.geno_dose_[input.keep_[i]][marker];
                } else {
                    genotypes(i, j) = 1e6;
                    have_mis = true;
                }
            }
            input.geno_dose_[i].clear();
        } else {
            for (unsigned long j = 0; j < num_markers; j++) {
                const int marker = input.include_[j];
                const int sample = input.keep_[i];
                if (!input.snp1_[marker][sample] || input.snp2_[marker][sample]) {
                    if (matches[marker]) genotypes(i, j) = input.snp1_[marker][sample] + input.snp2_[marker][sample];
                    else genotypes(i, j) = 2.0 - (input.snp1_[marker][sample] + input.snp2_[marker][sample]);
                } else {
                    genotypes(i, j) = 1e6;
                    have_mis = true;
                }
            }
        }
    }
    return have_mis;
}

bool make_dominance(const Input& input, Eigen::MatrixXf& genotypes) {
    bool have_mis = false;
    const unsigned long num_samples = input.keep_.size(), num_markers = input.include_.size();
    const std::vector<char> matches = reference_matches(input);

    genotypes.resize(0, 0);
    genotypes.resize(num_samples, num_markers);
    #pragma omp parallel for
    for (unsigned long i = 0; i < num_samples; i++) {
        if (input.dosage_) {
            for (unsigned long j = 0; j < num_markers; j++) {
                const int marker = input.include_[j];
                if (input.geno_dose_[input.keep_[i]][marker] < 1e5) {
                    if (matches[marker]) genotypes(i, j) = input.geno_dose_[input.keep_[i]][marker];
                    else genotypes(i, j) = 2.0 - input.geno_dose_[input.keep_[i]][marker];
                    if (genotypes(i, j) < 0.5) genotypes(i, j) = 0.0;
                    else if (genotypes(i, j) < 1.5) genotypes(i, j) = input.mu_[marker];
                    else genotypes(i, j) = 2.0 * input.mu_[marker] - 2.0;
                } else {
                    genotypes(i, j) = 1e6;
                    have_mis = true;
                }
            }
            input.geno_dose_[i].clear();
        } else {
            for (unsigned long j = 0; j < num_markers; j++) {
                const int marker = input.include_[j];
                const int sample = input.keep_[i];
                if (!input.snp1_[marker][sample] || input.snp2_[marker][sample]) {
                    if (matches[marker]) genotypes(i, j) = input.snp1_[marker][sample] + input.snp2_[marker][sample];
                    else genotypes(i, j) = 2.0 - (input.snp1_[marker][sample] + input.snp2_[marker][sample]);
                    if (genotypes(i, j) < 0.5) genotypes(i, j) = 0.0;
                    else if (genotypes(i, j) < 1.5) genotypes(i, j) = input.mu_[marker];
                    else genotypes(i, j) = 2.0 * input.mu_[marker] - 2.0;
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
                 Eigen::VectorXd& sd_snp, bool miss_with_mu, bool divid_by_std) {
    const unsigned long num_samples = input.keep_.size(), num_markers = input.include_.size();
    sd_snp.resize(num_markers);
    if (input.dosage_) {
        for (unsigned long j = 0; j < num_markers; j++) {
            sd_snp[j] = (genotypes.col(j) - Eigen::VectorXf::Constant(num_samples, input.mu_[input.include_[j]])).squaredNorm() / (num_samples - 1.0);
        }
    } else {
        for (unsigned long j = 0; j < num_markers; j++) {
            sd_snp[j] = input.mu_[input.include_[j]] * (1.0 - 0.5 * input.mu_[input.include_[j]]);
        }
    }
    if (divid_by_std) {
        for (unsigned long j = 0; j < num_markers; j++) {
            if (std::fabs(sd_snp[j]) < 1.0e-50) sd_snp[j] = 0.0;
            else sd_snp[j] = std::sqrt(1.0 / sd_snp[j]);
        }
    }

    // MatrixXf is column-major, so the samples of one marker are consecutive
    // in memory. The previous sample-major loop visited a different page (and
    // TLB entry) for every element; walking marker by marker is contiguous.
    // The store is unconditional so the loop vectorizes: a missing value
    // keeps its bits unless miss_with_mu replaces it, exactly as before.
    #pragma omp parallel for
    for (unsigned long j = 0; j < num_markers; j++) {
        const double mu = input.mu_[input.include_[j]];
        const double sd = sd_snp[j];
        float* column = genotypes.col(j).data();
        for (unsigned long i = 0; i < num_samples; i++) {
            const float value = column[i];
            // Both operations run in double and round to float, as the
            // compound assignments they replace did.
            const float centered = static_cast<float>(static_cast<double>(value) - mu);
            const float scaled = static_cast<float>(static_cast<double>(centered) * sd);
            const float missing = miss_with_mu ? 0.0f : value;
            column[i] = value < 1e5 ? (divid_by_std ? scaled : centered) : missing;
        }
    }
}

void scale_xchr(const Input& input, Eigen::MatrixXf& genotypes, bool miss_with_mu) {
    const double male_scale = std::sqrt(0.5);
    const unsigned long num_samples = input.keep_.size(), num_markers = input.include_.size();
    #pragma omp parallel for
    for (unsigned long i = 0; i < num_samples; i++) {
        if (input.sex_[input.keep_[i]] == 1) {
            for (unsigned long j = 0; j < num_markers; j++) {
                if (genotypes(i, j) < 1e5) genotypes(i, j) *= male_scale;
                else if (miss_with_mu) genotypes(i, j) = 0.0;
            }
        }
    }
}

void standardize_dominance(const Input& input, Eigen::MatrixXf& genotypes,
                           Eigen::VectorXd& sd_snp, bool miss_with_mu, bool divid_by_std) {
    const unsigned long num_samples = input.keep_.size(), num_markers = input.include_.size();
    sd_snp.resize(num_markers);
    if (input.dosage_) {
        #pragma omp parallel for
        for (unsigned long j = 0; j < num_markers; j++) {
            for (unsigned long i = 0; i < num_samples; i++) {
                const double centered_value = genotypes(i, j) - input.mu_[input.include_[j]];
                sd_snp[j] += centered_value * centered_value;
            }
            sd_snp[j] /= (num_samples - 1.0);
        }
    } else {
        for (unsigned long j = 0; j < num_markers; j++) {
            sd_snp[j] = input.mu_[input.include_[j]] * (1.0 - 0.5 * input.mu_[input.include_[j]]);
        }
    }
    if (divid_by_std) {
        for (unsigned long j = 0; j < num_markers; j++) {
            if (std::fabs(sd_snp[j]) < 1.0e-50) sd_snp[j] = 0.0;
            else sd_snp[j] = 1.0 / sd_snp[j];
        }
    } else {
        for (unsigned long j = 0; j < num_markers; j++) sd_snp[j] = sd_snp[j] * sd_snp[j];
    }
    std::vector<double> psq(num_markers);
    for (unsigned long j = 0; j < num_markers; j++) {
        psq[j] = 0.5 * input.mu_[input.include_[j]] * input.mu_[input.include_[j]];
    }

    #pragma omp parallel for
    for (unsigned long i = 0; i < num_samples; i++) {
        for (unsigned long j = 0; j < num_markers; j++) {
            if (genotypes(i, j) < 1e5) {
                genotypes(i, j) -= psq[j];
                if (divid_by_std) genotypes(i, j) *= sd_snp[j];
            } else if (miss_with_mu) {
                genotypes(i, j) = 0.0;
            }
        }
    }
}

bool make_subset(const Input& input, const std::vector<int>& snp_indices,
                 bool divid_by_std, Eigen::MatrixXf& genotypes) {
    if (snp_indices.empty()) return false;
    const int num_samples = input.keep_.size(), num_markers = snp_indices.size();

    genotypes.resize(num_samples, num_markers);
    const std::vector<char> matches = reference_matches(input);
    #pragma omp parallel for
    for (int i = 0; i < num_samples; i++) {
        for (int j = 0; j < num_markers; j++) {
            const int marker_index = input.include_[snp_indices[j]];
            const int sample = input.keep_[i];
            if (!input.snp1_[marker_index][sample] || input.snp2_[marker_index][sample]) {
                if (matches[marker_index]) genotypes(i, j) = input.snp1_[marker_index][sample] + input.snp2_[marker_index][sample];
                else genotypes(i, j) = 2.0 - (input.snp1_[marker_index][sample] + input.snp2_[marker_index][sample]);
                genotypes(i, j) -= input.mu_[marker_index];
            } else {
                genotypes(i, j) = 0.0;
            }
        }
    }

    if (divid_by_std) {
        std::vector<double> sd_snp(num_markers);
        for (int j = 0; j < num_markers; j++) {
            const int marker_index = input.include_[snp_indices[j]];
            sd_snp[j] = input.mu_[marker_index] * (1.0 - 0.5 * input.mu_[marker_index]);
            if (std::fabs(sd_snp[j]) < 1.0e-50) sd_snp[j] = 0.0;
            else sd_snp[j] = std::sqrt(1.0 / sd_snp[j]);
        }
        for (int j = 0; j < num_markers; j++) genotypes.col(j) = genotypes.col(j).array() * sd_snp[j];
    }
    return true;
}

bool make_dominance_subset(const Input& input, const std::vector<int>& snp_indices,
                           bool divid_by_std, Eigen::MatrixXf& genotypes) {
    if (snp_indices.empty()) return false;
    const int num_samples = input.keep_.size(), num_markers = snp_indices.size();

    genotypes.resize(num_samples, num_markers);
    const std::vector<char> matches = reference_matches(input);
    #pragma omp parallel for
    for (int i = 0; i < num_samples; i++) {
        for (int j = 0; j < num_markers; j++) {
            const int marker_index = input.include_[snp_indices[j]];
            const int sample = input.keep_[i];
            if (!input.snp1_[marker_index][sample] || input.snp2_[marker_index][sample]) {
                if (matches[marker_index]) genotypes(i, j) = input.snp1_[marker_index][sample] + input.snp2_[marker_index][sample];
                else genotypes(i, j) = 2.0 - (input.snp1_[marker_index][sample] + input.snp2_[marker_index][sample]);
                if (genotypes(i, j) < 0.5) genotypes(i, j) = 0.0;
                else if (genotypes(i, j) < 1.5) genotypes(i, j) = input.mu_[marker_index];
                else genotypes(i, j) = 2.0 * input.mu_[marker_index] - 2.0;
                genotypes(i, j) -= 0.5 * input.mu_[marker_index] * input.mu_[marker_index];
            } else {
                genotypes(i, j) = 0.0;
            }
        }
    }

    if (divid_by_std) {
        std::vector<double> sd_snp(num_markers);
        for (int j = 0; j < num_markers; j++) {
            const int marker_index = input.include_[snp_indices[j]];
            sd_snp[j] = input.mu_[marker_index] * (1.0 - 0.5 * input.mu_[marker_index]);
            if (std::fabs(sd_snp[j]) < 1.0e-50) sd_snp[j] = 0.0;
            else sd_snp[j] = 1.0 / sd_snp[j];
        }
        for (int j = 0; j < num_markers; j++) genotypes.col(j) = genotypes.col(j).array() * sd_snp[j];
    }
    return true;
}
} // namespace genotype_matrix
