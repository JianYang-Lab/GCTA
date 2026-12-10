#include "data/individual/GenotypeMatrix.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace genotype_matrix {
namespace {

// Whether a marker's counted allele is the reference allele. The check
// depends on the marker alone, so evaluate it once per marker instead of
// once per sample inside the OpenMP loops below. The subset readers are
// called once per window, gene or block, so the check is evaluated for the
// markers of that call only: scanning the whole panel made a window of a
// few dozen markers cost a walk over every allele string.
bool reference_matches(const Input& input, std::size_t marker) {
    return marker < input.ref_a_.size() && input.allele1_[marker] == input.ref_a_[marker];
}

// The observed call in the orientation the matrix counts: the dosage itself
// when allele1 is the reference allele, its complement otherwise.
inline float oriented_call(float dosage, bool counted_is_reference) {
    return counted_is_reference ? dosage : static_cast<float>(2.0 - dosage);
}

// Dominance coding of an observed call: below 0.5 becomes 0, below 1.5 the
// allele frequency, otherwise 2 * freq - 2.
inline float dominance_code(float value, double freq) {
    if (value < 0.5) return 0.0f;
    if (value < 1.5) return static_cast<float>(freq);
    return static_cast<float>(2.0 * freq - 2.0);
}

// Clears the dosage rows after use, the legacy destructive behavior. The
// rows are indexed by sample exactly as they are read, so only the rows that
// were read are cleared: clearing the first keep_.size() rows instead wiped
// rows that a non-prefix keep_ had not read and left the read rows in place.
void clear_dosage_rows(const Input& input) {
    for (const int sample : input.keep_) input.geno_dose_[sample].clear();
}

// Fills genotypes with the observed calls and with 1e6 for a missing call;
// returns whether a missing call was seen. make and make_dominance share this
// walk: with Dominance set, an oriented call is stored as its dominance
// coding, otherwise as it is. It goes marker by marker because MatrixXf is
// column-major: a marker's samples are then consecutive in memory and each
// bit plane is read in order, where the former sample-major loop touched a
// different page for every element written. The two input kinds are separate
// OpenMP regions so that each keeps its own walk.
template <bool Dominance>
bool make_calls(const Input& input, Eigen::MatrixXf& genotypes) {
    bool have_mis = false;
    const std::size_t num_samples = input.keep_.size();
    const Eigen::Index num_markers = static_cast<Eigen::Index>(input.include_.size());
    // One byte per marker rather than std::vector<bool>: the bit-packed
    // specialization hands out proxy references, so every element costs a
    // shift and a mask and writes to different elements of one word race
    // between threads.
    std::vector<uint8_t> matches(input.include_.size());
    for (std::size_t k = 0; k < matches.size(); k++) {
        matches[k] = reference_matches(input, input.include_[k]);
    }

    genotypes.resize(0, 0);
    genotypes.resize(static_cast<Eigen::Index>(num_samples), num_markers);
    if (input.dosage_) {
        #pragma omp parallel for reduction(|| : have_mis)
        for (Eigen::Index j = 0; j < num_markers; j++) {
            const int marker = input.include_[j];
            const bool counted_is_reference = matches[j] != 0;
            // Only the dominance coding reads the allele frequency, and it
            // reads it once per marker.
            const double freq = Dominance ? input.mu_[marker] : 0.0;
            float* column = genotypes.col(j).data();
            for (std::size_t i = 0; i < num_samples; i++) {
                const float dose = input.geno_dose_[input.keep_[i]][marker];
                if (dose < 1e5) {
                    const float call = oriented_call(dose, counted_is_reference);
                    column[i] = Dominance ? dominance_code(call, freq) : call;
                } else {
                    column[i] = 1e6;
                    have_mis = true;
                }
            }
        }
        clear_dosage_rows(input);
    } else {
        #pragma omp parallel for reduction(|| : have_mis)
        for (Eigen::Index j = 0; j < num_markers; j++) {
            const int marker = input.include_[j];
            const bool counted_is_reference = matches[j] != 0;
            const double freq = Dominance ? input.mu_[marker] : 0.0;
            const std::vector<bool>& first = input.snp1_[marker];
            const std::vector<bool>& second = input.snp2_[marker];
            float* column = genotypes.col(j).data();
            for (std::size_t i = 0; i < num_samples; i++) {
                const int sample = input.keep_[i];
                if (!first[sample] || second[sample]) {
                    const float call = oriented_call(static_cast<float>(first[sample] + second[sample]), counted_is_reference);
                    column[i] = Dominance ? dominance_code(call, freq) : call;
                } else {
                    column[i] = 1e6;
                    have_mis = true;
                }
            }
        }
    }
    return have_mis;
}

} // namespace

bool make(const Input& input, Eigen::MatrixXf& genotypes) {
    return make_calls<false>(input, genotypes);
}

bool make_dominance(const Input& input, Eigen::MatrixXf& genotypes) {
    return make_calls<true>(input, genotypes);
}

void standardize(const Input& input, Eigen::MatrixXf& genotypes,
                 Eigen::VectorXd& sd_snp, bool miss_with_mu, bool divid_by_std) {
    const Eigen::Index num_samples = static_cast<Eigen::Index>(input.keep_.size());
    const Eigen::Index num_markers = static_cast<Eigen::Index>(input.include_.size());
    sd_snp.resize(num_markers);
    if (input.dosage_) {
        for (Eigen::Index j = 0; j < num_markers; j++) {
            sd_snp[j] = (genotypes.col(j) - Eigen::VectorXf::Constant(num_samples, input.mu_[input.include_[j]])).squaredNorm() / (num_samples - 1.0);
        }
    } else {
        for (Eigen::Index j = 0; j < num_markers; j++) {
            sd_snp[j] = input.mu_[input.include_[j]] * (1.0 - 0.5 * input.mu_[input.include_[j]]);
        }
    }
    if (divid_by_std) {
        for (Eigen::Index j = 0; j < num_markers; j++) {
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
    for (Eigen::Index j = 0; j < num_markers; j++) {
        const double mu = input.mu_[input.include_[j]];
        const double sd = sd_snp[j];
        float* column = genotypes.col(j).data();
        for (Eigen::Index i = 0; i < num_samples; i++) {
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
    const std::size_t num_samples = input.keep_.size();
    const Eigen::Index num_markers = static_cast<Eigen::Index>(input.include_.size());
    // The walk is marker-major (see make_calls), so each sample's sex is
    // resolved once instead of once per marker. A byte mask like the ones
    // make_calls builds.
    std::vector<uint8_t> is_male(num_samples);
    for (std::size_t i = 0; i < num_samples; i++) is_male[i] = input.sex_[input.keep_[i]] == 1;
    #pragma omp parallel for
    for (Eigen::Index j = 0; j < num_markers; j++) {
        float* column = genotypes.col(j).data();
        for (std::size_t i = 0; i < num_samples; i++) {
            if (!is_male[i]) continue;
            const float value = column[i];
            if (value < 1e5) column[i] = static_cast<float>(static_cast<double>(value) * male_scale);
            else if (miss_with_mu) column[i] = 0.0f;
        }
    }
}

void standardize_dominance(const Input& input, Eigen::MatrixXf& genotypes,
                           Eigen::VectorXd& sd_snp, bool miss_with_mu, bool divid_by_std) {
    const Eigen::Index num_samples = static_cast<Eigen::Index>(input.keep_.size());
    const Eigen::Index num_markers = static_cast<Eigen::Index>(input.include_.size());
    sd_snp.resize(num_markers);
    if (input.dosage_) {
        // The caller passes an empty vector and resize leaves its coefficients
        // uninitialised, so accumulating without this started the variance
        // from whatever the allocator returned.
        sd_snp.setZero();
        #pragma omp parallel for
        for (Eigen::Index j = 0; j < num_markers; j++) {
            for (Eigen::Index i = 0; i < num_samples; i++) {
                const double centered_value = genotypes(i, j) - input.mu_[input.include_[j]];
                sd_snp[j] += centered_value * centered_value;
            }
            sd_snp[j] /= (num_samples - 1.0);
        }
    } else {
        for (Eigen::Index j = 0; j < num_markers; j++) {
            sd_snp[j] = input.mu_[input.include_[j]] * (1.0 - 0.5 * input.mu_[input.include_[j]]);
        }
    }
    if (divid_by_std) {
        for (Eigen::Index j = 0; j < num_markers; j++) {
            if (std::fabs(sd_snp[j]) < 1.0e-50) sd_snp[j] = 0.0;
            else sd_snp[j] = 1.0 / sd_snp[j];
        }
    } else {
        for (Eigen::Index j = 0; j < num_markers; j++) sd_snp[j] = sd_snp[j] * sd_snp[j];
    }
    std::vector<double> psq(num_markers);
    for (Eigen::Index j = 0; j < num_markers; j++) {
        psq[j] = 0.5 * input.mu_[input.include_[j]] * input.mu_[input.include_[j]];
    }

    #pragma omp parallel for
    for (Eigen::Index j = 0; j < num_markers; j++) {
        const double shift = psq[j];
        const double scale = sd_snp[j];
        float* column = genotypes.col(j).data();
        for (Eigen::Index i = 0; i < num_samples; i++) {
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
    std::vector<uint8_t> matches(num_markers);
    for (int j = 0; j < num_markers; j++) {
        matches[j] = reference_matches(input, input.include_[snp_indices[j]]);
    }
    #pragma omp parallel for
    for (int i = 0; i < num_samples; i++) {
        for (int j = 0; j < num_markers; j++) {
            const int marker_index = input.include_[snp_indices[j]];
            const int sample = input.keep_[i];
            if (!input.snp1_[marker_index][sample] || input.snp2_[marker_index][sample]) {
                if (matches[j]) genotypes(i, j) = input.snp1_[marker_index][sample] + input.snp2_[marker_index][sample];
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
    std::vector<uint8_t> matches(num_markers);
    for (int j = 0; j < num_markers; j++) {
        matches[j] = reference_matches(input, input.include_[snp_indices[j]]);
    }
    #pragma omp parallel for
    for (int i = 0; i < num_samples; i++) {
        for (int j = 0; j < num_markers; j++) {
            const int marker_index = input.include_[snp_indices[j]];
            const int sample = input.keep_[i];
            if (!input.snp1_[marker_index][sample] || input.snp2_[marker_index][sample]) {
                if (matches[j]) genotypes(i, j) = input.snp1_[marker_index][sample] + input.snp2_[marker_index][sample];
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
