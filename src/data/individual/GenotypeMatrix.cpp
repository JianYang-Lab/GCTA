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

// The observed call in the orientation the matrix counts: the dosage itself
// when allele1 is the reference allele, its complement otherwise.
inline float oriented_call(float dosage, bool counted_is_reference) {
    return counted_is_reference ? dosage : static_cast<float>(2.0 - dosage);
}

// Dominance coding of an observed call: below 0.5 becomes 0, below 1.5 the
// allele frequency, otherwise 2 * frequency - 2.
inline float dominance_code(float value, double frequency) {
    if (value < 0.5) return 0.0f;
    if (value < 1.5) return static_cast<float>(frequency);
    return static_cast<float>(2.0 * frequency - 2.0);
}

} // namespace

bool make(const Input& input, Eigen::MatrixXf& genotypes) {
    bool have_mis = false;
    const unsigned long num_samples = input.keep_.size(), num_markers = input.include_.size();
    const std::vector<char> matches = reference_matches(input);

    genotypes.resize(0, 0);
    genotypes.resize(num_samples, num_markers);
    // MatrixXf is column-major, so a marker's samples are consecutive in
    // memory and each bit plane is read in order; the former sample-major
    // loop touched a different page for every element written. The two
    // branches are separate OpenMP regions so that each keeps its own walk.
    if (input.dosage_) {
        #pragma omp parallel for reduction(|| : have_mis)
        for (unsigned long j = 0; j < num_markers; j++) {
            const int marker = input.include_[j];
            const bool counted_is_reference = matches[marker];
            float* column = genotypes.col(j).data();
            for (unsigned long i = 0; i < num_samples; i++) {
                const float dose = input.geno_dose_[input.keep_[i]][marker];
                if (dose < 1e5) {
                    column[i] = oriented_call(dose, counted_is_reference);
                } else {
                    column[i] = 1e6;
                    have_mis = true;
                }
            }
        }
        for (unsigned long i = 0; i < num_samples; i++) input.geno_dose_[i].clear();
    } else {
        #pragma omp parallel for reduction(|| : have_mis)
        for (unsigned long j = 0; j < num_markers; j++) {
            const int marker = input.include_[j];
            const bool counted_is_reference = matches[marker];
            const std::vector<bool>& first = input.snp1_[marker];
            const std::vector<bool>& second = input.snp2_[marker];
            float* column = genotypes.col(j).data();
            for (unsigned long i = 0; i < num_samples; i++) {
                const int sample = input.keep_[i];
                if (!first[sample] || second[sample]) {
                    column[i] = oriented_call(static_cast<float>(first[sample] + second[sample]), counted_is_reference);
                } else {
                    column[i] = 1e6;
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
    if (input.dosage_) {
        #pragma omp parallel for reduction(|| : have_mis)
        for (unsigned long j = 0; j < num_markers; j++) {
            const int marker = input.include_[j];
            const bool counted_is_reference = matches[marker];
            const double frequency = input.mu_[marker];
            float* column = genotypes.col(j).data();
            for (unsigned long i = 0; i < num_samples; i++) {
                const float dose = input.geno_dose_[input.keep_[i]][marker];
                if (dose < 1e5) {
                    column[i] = dominance_code(oriented_call(dose, counted_is_reference), frequency);
                } else {
                    column[i] = 1e6;
                    have_mis = true;
                }
            }
        }
        for (unsigned long i = 0; i < num_samples; i++) input.geno_dose_[i].clear();
    } else {
        #pragma omp parallel for reduction(|| : have_mis)
        for (unsigned long j = 0; j < num_markers; j++) {
            const int marker = input.include_[j];
            const bool counted_is_reference = matches[marker];
            const double frequency = input.mu_[marker];
            const std::vector<bool>& first = input.snp1_[marker];
            const std::vector<bool>& second = input.snp2_[marker];
            float* column = genotypes.col(j).data();
            for (unsigned long i = 0; i < num_samples; i++) {
                const int sample = input.keep_[i];
                if (!first[sample] || second[sample]) {
                    column[i] = dominance_code(oriented_call(static_cast<float>(first[sample] + second[sample]), counted_is_reference),
                                               frequency);
                } else {
                    column[i] = 1e6;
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
    // The walk is marker-major (see make), so each sample's sex is resolved
    // once instead of once per marker.
    std::vector<char> is_male(num_samples);
    for (unsigned long i = 0; i < num_samples; i++) is_male[i] = input.sex_[input.keep_[i]] == 1;
    #pragma omp parallel for
    for (unsigned long j = 0; j < num_markers; j++) {
        float* column = genotypes.col(j).data();
        for (unsigned long i = 0; i < num_samples; i++) {
            if (!is_male[i]) continue;
            const float value = column[i];
            if (value < 1e5) column[i] = static_cast<float>(static_cast<double>(value) * male_scale);
            else if (miss_with_mu) column[i] = 0.0f;
        }
    }
}

void standardize_dominance(const Input& input, Eigen::MatrixXf& genotypes,
                           Eigen::VectorXd& sd_snp, bool miss_with_mu, bool divid_by_std) {
    const unsigned long num_samples = input.keep_.size(), num_markers = input.include_.size();
    sd_snp.resize(num_markers);
    if (input.dosage_) {
        // The caller passes an empty vector and resize leaves its coefficients
        // uninitialised, so accumulating without this started the variance
        // from whatever the allocator returned.
        sd_snp.setZero();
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
    for (unsigned long j = 0; j < num_markers; j++) {
        const double shift = psq[j];
        const double scale = sd_snp[j];
        float* column = genotypes.col(j).data();
        for (unsigned long i = 0; i < num_samples; i++) {
            const float value = column[i];
            if (value < 1e5) {
                const float shifted = static_cast<float>(static_cast<double>(value) - shift);
                column[i] = divid_by_std ? static_cast<float>(static_cast<double>(shifted) * scale) : shifted;
            } else if (miss_with_mu) {
                column[i] = 0.0f;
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
