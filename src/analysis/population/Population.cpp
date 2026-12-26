#include "analysis/population/Population.h"

#include "data/individual/GenotypeWordDecoder.hpp"

#include "infra/Logger.h"
#include "infra/popcount.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

// One block owns one word of the bit planes, so a block holds 64 samples and
// walks the markers once. The block loop then reads each plane row a word at a
// time instead of a bit at a time, which is what the row layout is for.
constexpr int IBC_SAMPLE_BLOCK = 64;
static_assert(IBC_SAMPLE_BLOCK == 64, "a block must own exactly one bit-plane word");

} // namespace

population::MuResult population::calculate_mu(const MuInput& input) {
    const std::size_t sample_count = input.keep_.size();
    std::vector<double> auto_fac(sample_count, 1.0);
    std::vector<double> x_fac(sample_count, 1.0);
    std::vector<double> fac(sample_count, 0.5);
    bool no_sex_info = false;
    int male_count = 0;
    for (std::size_t i = 0; i < sample_count; i++) {
        if (input.sex_[input.keep_[i]] == 1) {
            x_fac[i] = 0.5;
            male_count++;
        } else if (input.sex_[input.keep_[i]] == 2) {
            x_fac[i] = 1.0;
        } else {
            x_fac[i] = 1.0;
            no_sex_info = true;
        }
    }

    // The non-dosage loop reads the bit planes by sample position, so the
    // kept positions and the male positions are packed into masks once per
    // call instead of once per marker.
    std::size_t max_sample = 0;
    for (std::size_t i = 0; i < sample_count; i++) {
        max_sample = std::max(max_sample, static_cast<std::size_t>(input.keep_[i]));
    }
    const std::size_t mask_word_count = sample_count == 0 ? 0 : max_sample / 64 + 1;
    std::vector<std::uint64_t> kept_mask(mask_word_count, 0);
    std::vector<std::uint64_t> male_mask(mask_word_count, 0);
    for (std::size_t i = 0; i < sample_count; i++) {
        const std::size_t sample = static_cast<std::size_t>(input.keep_[i]);
        kept_mask[sample / 64] |= std::uint64_t{1} << (sample % 64);
        if (input.sex_[sample] == 1) male_mask[sample / 64] |= std::uint64_t{1} << (sample % 64);
    }
    std::uint64_t kept_total = 0;
    std::uint64_t male_total = 0;
    for (std::size_t word_idx = 0; word_idx < mask_word_count; word_idx++) {
        kept_total += infra::popcount64(kept_mask[word_idx]);
        male_total += infra::popcount64(male_mask[word_idx]);
    }
    const bool mixed_x_weights = male_count > 0 && male_count < static_cast<int>(sample_count);

    MuResult result;
    result.mu_.resize(input.snp_count_);
    #pragma omp parallel for
    for (std::size_t j = 0; j < input.include_.size(); j++) {
        const int marker = input.include_[j];
        const std::vector<double>* weights = &auto_fac;
        if (input.chromosomes_[marker] == input.autosome_count_ + 1) {
            weights = &x_fac;
        } else if (input.chromosomes_[marker] > input.autosome_count_ + 1) {
            weights = &fac;
        }

        double fcount = 0.0;
        if (input.dosage_) {
            for (std::size_t i = 0; i < input.keep_.size(); i++) {
                const float value = input.geno_dose_[input.keep_[i]][marker];
                if (value < 1e5) {
                    result.mu_[marker] += (*weights)[i] * value;
                    fcount += (*weights)[i];
                }
            }
        } else {
            // The comparison depends on the marker alone and was executed
            // once per sample inside the loop.
            const bool second_is_reference = input.second_alleles_[marker] == input.reference_alleles_[marker];
            const bool on_x = input.chromosomes_[marker] == input.autosome_count_ + 1;
            // Every genotype is 0, 1 or 2 and every weight is 1.0 or 0.5,
            // so every term and every partial sum is a multiple of 0.5 and
            // exactly representable. The sums below may therefore add the
            // same terms in a different order without changing the result.
            //
            // auto_fac is 1.0, fac is 0.5 and x_fac is 0.5 for males and 1.0
            // otherwise, so each marker's weight is a base value with a
            // discount for males on X; popcounts of the class words and of
            // their intersection with the male mask give the exact weight
            // sums without visiting the samples one by one.
            double base_weight = 1.0;
            double male_weight_discount = 0.0;
            if (on_x) {
                base_weight = male_count == static_cast<int>(sample_count) ? 0.5 : 1.0;
                if (mixed_x_weights) male_weight_discount = 0.5;
            } else if (input.chromosomes_[marker] > input.autosome_count_ + 1) {
                base_weight = 0.5;
            }

            const BitRow& first_row = input.snp1_[marker];
            const BitRow& second_row = input.snp2_[marker];
            const std::uint64_t* first_bits = first_row.data();
            const std::uint64_t* second_bits = second_row.data();
            const std::size_t last_word = std::min(std::min(first_row.word_count(), second_row.word_count()),
                                                   mask_word_count);
            std::uint64_t count01 = 0;
            std::uint64_t count11 = 0;
            std::uint64_t count_missing = 0;
            std::uint64_t male01 = 0;
            std::uint64_t male11 = 0;
            std::uint64_t male_missing = 0;
            for (std::size_t word_idx = 0; word_idx < last_word; word_idx++) {
                const std::uint64_t kept = kept_mask[word_idx];
                const std::uint64_t first = first_bits[word_idx] & kept;
                const std::uint64_t second = second_bits[word_idx] & kept;
                const std::uint64_t hetero = ~first & second;
                const std::uint64_t homo = first & second;
                const std::uint64_t missing = first & ~second;
                count01 += infra::popcount64(hetero);
                count11 += infra::popcount64(homo);
                count_missing += infra::popcount64(missing);
                if (male_weight_discount > 0.0) {
                    const std::uint64_t male = male_mask[word_idx];
                    male01 += infra::popcount64(hetero & male);
                    male11 += infra::popcount64(homo & male);
                    male_missing += infra::popcount64(missing & male);
                }
            }
            const double weight01 = base_weight * static_cast<double>(count01) -
                                    male_weight_discount * static_cast<double>(male01);
            const double weight11 = base_weight * static_cast<double>(count11) -
                                    male_weight_discount * static_cast<double>(male11);
            const double kept_weight = base_weight * static_cast<double>(kept_total) -
                                       male_weight_discount * static_cast<double>(male_total);
            const double missing_weight = base_weight * static_cast<double>(count_missing) -
                                          male_weight_discount * static_cast<double>(male_missing);
            fcount = kept_weight - missing_weight;
            if (second_is_reference) {
                const double weight00 = fcount - weight01 - weight11;
                result.mu_[marker] += 2.0 * weight00 + weight01;
            } else {
                result.mu_[marker] += weight01 + 2.0 * weight11;
            }
        }
        if (fcount > 0.0) result.mu_[marker] /= fcount;
    }

    if (no_sex_info) {
        for (std::size_t j = 0; j < input.include_.size(); j++) {
            if (input.chromosomes_[input.include_[j]] == input.autosome_count_ + 1) {
                result.missing_sex_on_x_ = true;
                break;
            }
        }
    }
    return result;
}

void population::write_paa(const std::string& ancestral_allele_file, const PaaInput& input,
                           const std::string& output_prefix) {
    std::ifstream ancestral_file(ancestral_allele_file);
    if (!ancestral_file) LOGGER.e(0, "cannot open the file [" + ancestral_allele_file + "] to read.");

    LOGGER << "Reading ancestral alleles of the SNPs from [" + ancestral_allele_file + "]." << std::endl;
    std::vector<std::string> ancestral(input.snp_name_map_.size(), ".");
    const auto end = input.snp_name_map_.end();
    std::string snp;
    std::string allele = ".";
    int count = 0;
    while (ancestral_file) {
        ancestral_file >> snp;
        if (ancestral_file.eof()) break;
        const auto found = input.snp_name_map_.find(snp);
        ancestral_file >> allele;
        if (found != end && allele != ".") {
            ancestral[found->second] = allele;
            count++;
        }
    }
    ancestral_file.close();
    LOGGER << "Ancestral alleles for " << count << " SNPs are included from [" + ancestral_allele_file + "]." << std::endl;

    LOGGER << "Calculating proportion of ancestral alleles ..." << std::endl;
    const int sample_count = input.keep_.size();
    std::vector<double> hom_aa_rare(sample_count), hom_aa_common(sample_count);
    std::vector<double> hom_da_rare(sample_count), hom_da_common(sample_count);
    std::vector<double> het_aa_rare(sample_count), het_aa_common(sample_count), no_miss(sample_count);
    for (int i = 0; i < sample_count; i++) {
        for (std::size_t k = 0; k < input.include_.size(); k++) {
            const int marker = input.include_[k];
            if (ancestral[marker] == ".") continue;
            const int sample = input.keep_[i];
            if (!input.snp1_[marker][sample] || input.snp2_[marker][sample]) {
                const double value = input.snp1_[marker][sample] + input.snp2_[marker][sample];
                if (value < 0.1) {
                    if (input.reference_alleles_[marker] == ancestral[marker]) {
                        if (input.mu_[marker] > 1.0) hom_da_rare[i] += 1.0;
                        else hom_da_common[i] += 1.0;
                    } else {
                        if (input.mu_[marker] > 1.0) hom_aa_rare[i] += 1.0;
                        else hom_aa_common[i] += 1.0;
                    }
                } else if (value > 1.9) {
                    if (input.reference_alleles_[marker] == ancestral[marker]) {
                        if (input.mu_[marker] > 1.0) hom_aa_common[i] += 1.0;
                        else hom_aa_rare[i] += 1.0;
                    } else {
                        if (input.mu_[marker] > 1.0) hom_da_common[i] += 1.0;
                        else hom_da_rare[i] += 1.0;
                    }
                } else {
                    if (input.reference_alleles_[marker] == ancestral[marker]) {
                        if (input.mu_[marker] > 1.0) het_aa_common[i] += 1.0;
                        else het_aa_rare[i] += 1.0;
                    } else {
                        if (input.mu_[marker] > 1.0) het_aa_rare[i] += 1.0;
                        else het_aa_common[i] += 1.0;
                    }
                }
                no_miss[i] += 1.0;
            }
        }
        hom_aa_rare[i] /= no_miss[i];
        hom_aa_common[i] /= no_miss[i];
        hom_da_rare[i] /= no_miss[i];
        hom_da_common[i] /= no_miss[i];
        het_aa_rare[i] /= no_miss[i];
        het_aa_common[i] /= no_miss[i];
        LOGGER << i + 1 << " of " << sample_count << " individuals.\r";
    }

    const std::string output_file = output_prefix + ".paa";
    std::ofstream output(output_file);
    if (!output) LOGGER.e(0, "cannot open the file [" + output_file + "] to write.");
    output << "FID\tIID\tNOMISS\tHOM_AA_RARE\tHOM_AA_COMM\tHOM_DA_RARE\tHOM_DA_COMM\tHET_AA_RARE\tHET_AA_COMM" << std::endl;
    for (int i = 0; i < sample_count; i++) {
        output << input.family_ids_[i] << "\t" << input.individual_ids_[i] << "\t" << no_miss[i]
               << "\t" << hom_aa_rare[i] << "\t" << hom_aa_common[i] << "\t" << hom_da_rare[i]
               << "\t" << hom_da_common[i] << "\t" << het_aa_rare[i] << "\t" << het_aa_common[i] << std::endl;
    }
    output.close();
    LOGGER << "Proportion of ancestral alleles has been saved in file [" + output_file + "]." << std::endl;
}

void population::write_ibc(bool all_estimators, const IbcInput& input,
                           const std::string& output_prefix) {
    LOGGER << "Calculating the inbreeding coefficients ..." << std::endl;
    const int marker_count = input.include_.size();
    const int sample_count = input.keep_.size();
    std::vector<double> heterozygosity(marker_count), h_inverse(marker_count), weight(marker_count);
    std::vector<double> allele_freq(marker_count), p_over_q(marker_count), q_over_p(marker_count);
    #pragma omp parallel for
    for (int j = 0; j < marker_count; j++) {
        const int marker = input.include_[j];
        allele_freq[j] = 0.5 * input.mu_[marker];
        heterozygosity[j] = 2.0 * allele_freq[j] * (1.0 - allele_freq[j]);
        p_over_q[j] = allele_freq[j] / (1.0 - allele_freq[j]);
        if (std::fabs(p_over_q[j]) < 1.0e-50) q_over_p[j] = 0.0;
        else q_over_p[j] = 1.0 / p_over_q[j];
        weight[j] = heterozygosity[j] / (1.0 - heterozygosity[j]);
        if (std::fabs(heterozygosity[j]) < 1.0e-50) h_inverse[j] = 0.0;
        else h_inverse[j] = 1.0 / heterozygosity[j];
    }

    std::vector<double> f1(sample_count), f2(sample_count), f3(sample_count), no_miss(sample_count);
    std::vector<double> f1_weighted, f2_weighted, f4, f5, f6, f7, rare_hom, common_hom;
    std::vector<double> weight_sum, h_sum;
    if (all_estimators) {
        f4.resize(sample_count);
        f5.resize(sample_count);
        f6.resize(sample_count);
        f7.resize(sample_count);
        f1_weighted.resize(sample_count);
        f2_weighted.resize(sample_count);
        rare_hom.resize(sample_count);
        common_hom.resize(sample_count);
        weight_sum.resize(sample_count);
        h_sum.resize(sample_count);
    }

    // The counted allele depends on the marker alone; evaluate it once per
    // included marker instead of once per sample and marker.
    std::vector<std::uint8_t> second_is_reference(marker_count);
    for (int k = 0; k < marker_count; k++) {
        const int marker = input.include_[k];
        second_is_reference[k] = input.second_alleles_[marker] == input.reference_alleles_[marker];
    }

    if (genotype_word::keep_is_identity(input.keep_)) {
        // Every block owns its accumulators and visits the markers in order,
        // so each sample still receives its terms in marker order through the
        // same expressions as the scalar loop below.
        const int block_count = (sample_count + IBC_SAMPLE_BLOCK - 1) / IBC_SAMPLE_BLOCK;
        #pragma omp parallel for
        for (int block = 0; block < block_count; block++) {
            const int block_start = block * IBC_SAMPLE_BLOCK;
            const int block_size = std::min(IBC_SAMPLE_BLOCK, sample_count - block_start);
            double block_f1[IBC_SAMPLE_BLOCK] = {};
            double block_f2[IBC_SAMPLE_BLOCK] = {};
            double block_f3[IBC_SAMPLE_BLOCK] = {};
            double block_no_miss[IBC_SAMPLE_BLOCK] = {};
            double block_f4[IBC_SAMPLE_BLOCK] = {};
            double block_f5[IBC_SAMPLE_BLOCK] = {};
            double block_f6[IBC_SAMPLE_BLOCK] = {};
            double block_f7[IBC_SAMPLE_BLOCK] = {};
            double block_f1_weighted[IBC_SAMPLE_BLOCK] = {};
            double block_f2_weighted[IBC_SAMPLE_BLOCK] = {};
            double block_rare_hom[IBC_SAMPLE_BLOCK] = {};
            double block_common_hom[IBC_SAMPLE_BLOCK] = {};
            double block_sum_weight[IBC_SAMPLE_BLOCK] = {};
            double block_sum_h[IBC_SAMPLE_BLOCK] = {};
            for (int k = 0; k < marker_count; k++) {
                const int marker = input.include_[k];
                std::uint8_t codes[IBC_SAMPLE_BLOCK];
                genotype_word::decode_word(input.snp1_[marker].data()[block],
                                           input.snp2_[marker].data()[block], codes);
                for (int lane = 0; lane < block_size; lane++) {
                    const std::uint8_t code = codes[lane];
                    if (code != genotype_word::MISSING_CODE) {
                        double value = static_cast<double>(code);
                        if (second_is_reference[k]) value = 2.0 - value;
                        double term = (value - input.mu_[marker]) * (value - input.mu_[marker]);
                        if (all_estimators) block_f4[lane] += term;
                        term *= h_inverse[k];
                        block_f1[lane] += term;
                        if (all_estimators) block_f1_weighted[lane] += term * weight[k];
                        term = heterozygosity[k] - value * (2.0 - value);
                        if (all_estimators) block_f6[lane] += term;
                        term *= h_inverse[k];
                        block_f2[lane] += term;
                        if (all_estimators) block_f2_weighted[lane] += term * weight[k];
                        term = value * (value - 1.0 - input.mu_[marker]) + input.mu_[marker] * allele_freq[k];
                        block_f3[lane] += term * h_inverse[k];
                        if (all_estimators) {
                            block_f5[lane] += term;
                            block_sum_weight[lane] += weight[k];
                            block_sum_h[lane] += heterozygosity[k];
                            if (value < 0.1) block_f7[lane] += p_over_q[k];
                            else if (value > 1.9) block_f7[lane] += q_over_p[k];
                            if (value < 0.1) {
                                if (allele_freq[k] > 0.5) block_rare_hom[lane] += 1.0;
                                else block_common_hom[lane] += 1.0;
                            } else if (value > 1.9) {
                                if (allele_freq[k] < 0.5) block_rare_hom[lane] += 1.0;
                                else block_common_hom[lane] += 1.0;
                            }
                        }
                        block_no_miss[lane] += 1.0;
                    }
                }
            }
            for (int lane = 0; lane < block_size; lane++) {
                const int i = block_start + lane;
                f1[i] = block_f1[lane];
                f2[i] = block_f2[lane];
                f3[i] = block_f3[lane];
                no_miss[i] = block_no_miss[lane];
                if (all_estimators) {
                    f1_weighted[i] = block_f1_weighted[lane];
                    f2_weighted[i] = block_f2_weighted[lane];
                    f4[i] = block_f4[lane];
                    f5[i] = block_f5[lane];
                    f6[i] = block_f6[lane];
                    f7[i] = block_f7[lane];
                    rare_hom[i] = block_rare_hom[lane];
                    common_hom[i] = block_common_hom[lane];
                    weight_sum[i] = block_sum_weight[lane];
                    h_sum[i] = block_sum_h[lane];
                }
            }
        }
    } else {
        // A keep list that reorders or drops samples cannot read one word per
        // block, so every sample walks the markers as before.
        #pragma omp parallel for
        for (int i = 0; i < sample_count; i++) {
            double sum_weight = 0.0;
            double sum_h = 0.0;
            for (int k = 0; k < marker_count; k++) {
                const int marker = input.include_[k];
                const int sample = input.keep_[i];
                if (!input.snp1_[marker][sample] || input.snp2_[marker][sample]) {
                    double value = input.snp1_[marker][sample] + input.snp2_[marker][sample];
                    if (second_is_reference[k]) value = 2.0 - value;
                    double term = (value - input.mu_[marker]) * (value - input.mu_[marker]);
                    if (all_estimators) f4[i] += term;
                    term *= h_inverse[k];
                    f1[i] += term;
                    if (all_estimators) f1_weighted[i] += term * weight[k];
                    term = heterozygosity[k] - value * (2.0 - value);
                    if (all_estimators) f6[i] += term;
                    term *= h_inverse[k];
                    f2[i] += term;
                    if (all_estimators) f2_weighted[i] += term * weight[k];
                    term = value * (value - 1.0 - input.mu_[marker]) + input.mu_[marker] * allele_freq[k];
                    f3[i] += term * h_inverse[k];
                    if (all_estimators) {
                        f5[i] += term;
                        sum_weight += weight[k];
                        sum_h += heterozygosity[k];
                        if (value < 0.1) f7[i] += p_over_q[k];
                        else if (value > 1.9) f7[i] += q_over_p[k];
                        if (value < 0.1) {
                            if (allele_freq[k] > 0.5) rare_hom[i] += 1.0;
                            else common_hom[i] += 1.0;
                        } else if (value > 1.9) {
                            if (allele_freq[k] < 0.5) rare_hom[i] += 1.0;
                            else common_hom[i] += 1.0;
                        }
                    }
                    no_miss[i] += 1.0;
                }
            }
            if (all_estimators) {
                weight_sum[i] = sum_weight;
                h_sum[i] = sum_h;
            }
        }
    }

    for (int i = 0; i < sample_count; i++) {
        f1[i] /= no_miss[i];
        f2[i] /= no_miss[i];
        f3[i] /= no_miss[i];
        if (all_estimators) {
            f1_weighted[i] /= weight_sum[i];
            f2_weighted[i] /= weight_sum[i];
            f4[i] /= h_sum[i];
            f5[i] /= h_sum[i];
            f6[i] /= h_sum[i];
            rare_hom[i] /= no_miss[i];
            common_hom[i] /= no_miss[i];
            f7[i] /= no_miss[i];
        }
    }

    const std::string output_file = output_prefix + ".ibc";
    std::ofstream output(output_file);
    if (!output) LOGGER.e(0, "cannot open the file [" + output_file + "] to write.");
    if (all_estimators) {
        output << "FID\tIID\tNOMISS\tP_RARE_HOM\tP_COMM_HOM\tFhat1\tFhat1_w\tFhat2\tFhat2_w\tFhat3\tFhat4\tFhat5\tFhat6\tFhat7" << std::endl;
        for (int i = 0; i < sample_count; i++) {
            const int sample = input.keep_[i];
            output << input.family_ids_[sample] << "\t" << input.individual_ids_[sample] << "\t" << no_miss[i]
                   << "\t" << rare_hom[i] << "\t" << common_hom[i] << "\t" << f1[i] - 1.0
                   << "\t" << f1_weighted[i] - 1.0 << "\t" << f2[i] << "\t" << f2_weighted[i]
                   << "\t" << f3[i] << "\t" << f4[i] - 1.0 << "\t" << f5[i] << "\t" << f6[i]
                   << "\t" << f7[i] << std::endl;
        }
    } else {
        output << "FID\tIID\tNOMISS\tFhat1\tFhat2\tFhat3" << std::endl;
        for (int i = 0; i < sample_count; i++) {
            const int sample = input.keep_[i];
            output << input.family_ids_[sample] << "\t" << input.individual_ids_[sample] << "\t" << no_miss[i]
                   << "\t" << f1[i] - 1.0 << "\t" << f2[i] << "\t" << f3[i] << std::endl;
        }
    }
    output.close();
    LOGGER << "Inbreeding coefficients have been saved in the file [" + output_file + "]." << std::endl;
}

template <typename Scalar>
void population::standardize_subpopulations(Eigen::MatrixXf& genotypes, Vector<Scalar>& sd_snp,
                                            const Matrix<Scalar>& design,
                                            const std::vector<int>& include,
                                            const std::vector<double>& mu, bool dosage,
                                            bool divide_by_std, bool miss_with_mu) {
    // Subpopulation matching can shrink the design after genotype recoding. Keep
    // the legacy retained-prefix bound: trailing unmatched rows must not contribute.
    unsigned long i = 0, j = 0, num_samples = design.rows(), num_markers = include.size();
    sd_snp.resize(num_markers);
    if (dosage) {
        for (j = 0; j < num_markers; j++) {
            sd_snp[j] = (genotypes.col(j).head(num_samples) -
                         Eigen::VectorXf::Constant(num_samples, mu[include[j]]))
                            .squaredNorm() /
                        (num_samples - 1.0);
        }
    } else {
        for (j = 0; j < num_markers; j++) sd_snp[j] = mu[include[j]] * (1.0 - 0.5 * mu[include[j]]);
    }
    if (divide_by_std) {
        for (j = 0; j < num_markers; j++) {
            if (std::fabs(sd_snp[j]) < 1.0e-50) sd_snp[j] = 0.0;
            else sd_snp[j] = std::sqrt(1.0 / sd_snp[j]);
        }
    }

    const int population_count = design.cols();
    int popu = 0;
    std::vector<Vector<Scalar>> sd_snp_sub(population_count), mu_snp_sub(population_count);
    for (popu = 0; popu < population_count; popu++) {
        (mu_snp_sub[popu]).resize(num_markers);
        (sd_snp_sub[popu]).resize(num_markers);
        #pragma omp parallel for private(i)
        for (j = 0; j < num_markers; j++) {
            double m_sub = 0.0;
            (mu_snp_sub[popu])(j) = 0.0;
            for (i = 0; i < num_samples; i++) {
                if (genotypes(i, j) < 1e5 && design(i, popu) > 0.0) {
                    m_sub += 1.0;
                    (mu_snp_sub[popu])(j) += genotypes(i, j);
                }
            }
            (mu_snp_sub[popu])(j) /= m_sub;
            if (divide_by_std) {
                if (dosage) {
                    (sd_snp_sub[popu])(j) = 0.0;
                    for (i = 0; i < num_samples; i++) {
                        if (genotypes(i, j) < 1e5 && design(i, popu) > 0.0) {
                            (sd_snp_sub[popu])(j) += (genotypes(i, j) - (mu_snp_sub[popu])(j)) *
                                                     (genotypes(i, j) - (mu_snp_sub[popu])(j));
                        }
                    }
                    (sd_snp_sub[popu])(j) /= (m_sub - 1.0);
                } else {
                    (sd_snp_sub[popu])(j) = (mu_snp_sub[popu])(j) *
                                            (1.0 - 0.5 * (mu_snp_sub[popu])(j));
                }
                if ((sd_snp_sub[popu])(j) < 1.0e-50) (sd_snp_sub[popu])(j) = 0.0;
                else (sd_snp_sub[popu])(j) = 1.0 / std::sqrt((sd_snp_sub[popu])(j));
            }
        }
    }

    for (popu = 0; popu < population_count; popu++) {
        #pragma omp parallel for private(j)
        for (i = 0; i < num_samples; i++) {
            if (design(i, popu) > 0.0) {
                for (j = 0; j < num_markers; j++) {
                    if (genotypes(i, j) < 1e5) {
                        genotypes(i, j) -= (mu_snp_sub[popu])(j);
                        if (divide_by_std) genotypes(i, j) *= (sd_snp_sub[popu])(j);
                    } else if (miss_with_mu) genotypes(i, j) = 0.0;
                }
            }
        }
    }
}

void population::scale_chromosome_x(Eigen::MatrixXf& genotypes, const std::vector<int>& sex,
                                    const std::vector<int>& keep, bool miss_with_mu) {
    unsigned long i = 0, j = 0, num_samples = keep.size(), num_markers = genotypes.cols();
    double f_buf = std::sqrt(0.5);

    #pragma omp parallel for private(j)
    for (i = 0; i < num_samples; i++) {
        if (sex[keep[i]] == 1) {
            for (j = 0; j < num_markers; j++) {
                if (genotypes(i, j) < 1e5) genotypes(i, j) *= f_buf;
                else if (miss_with_mu) genotypes(i, j) = 0.0;
            }
        }
    }
}

population::SubpopulationMapping population::map_subpopulations(
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids,
    const std::vector<int>& keep,
    const std::vector<std::string>& ids,
    const std::vector<std::vector<std::string>>& label_rows) {
    std::map<std::string, int> sample_positions;
    const int num_kept = static_cast<int>(keep.size());
    for (int i = 0; i < num_kept; i++) {
        sample_positions.insert(std::make_pair(
            family_ids[keep[i]] + ":" + individual_ids[keep[i]], i));
    }

    SubpopulationMapping mapping;
    mapping.labels_.resize(keep.size());
    for (std::size_t i = 0; i < ids.size(); i++) {
        const auto found = sample_positions.find(ids[i]);
        if (found != sample_positions.end()) mapping.labels_[found->second] = label_rows[i][0];
    }

    mapping.names_ = mapping.labels_;
    std::stable_sort(mapping.names_.begin(), mapping.names_.end());
    mapping.names_.erase(std::unique(mapping.names_.begin(), mapping.names_.end()), mapping.names_.end());
    return mapping;
}

void population::write_fst(const FstInput& input, const std::string& output_prefix) {
    const int population_count = input.subpopulation_names_.size();
    Eigen::VectorXd n_sub(population_count);
    for (int i = 0; i < population_count; i++) n_sub[i] = input.design_.col(i).sum();
    const double n_bar = n_sub.mean();
    const double n_bar_total = n_bar * population_count;
    const double n_c = (n_bar_total - n_sub.squaredNorm() / n_bar_total) / (population_count - 1.0);

    const std::string output_file = output_prefix + ".fst";
    LOGGER << "\nSaving the Fst test results" << input.include_.size() << " SNPs to [" + output_file + "] ..." << std::endl;
    std::ofstream output(output_file);
    if (!output) LOGGER.e(0, "cannot open the file [" + output_file + "] to write.");
    output << "Chr\tSNP\tbp\trefA\t";
    for (int i = 0; i < population_count; i++) {
        output << "freq_" << input.subpopulation_names_[i] << "(n=" << n_sub[i] << ")\t";
    }
    output << "Fst" << std::endl;

    for (std::size_t i = 0; i < input.include_.size(); i++) {
        const int marker = input.include_[i];
        output << input.chromosomes_[marker] << "\t" << input.snp_names_[marker] << "\t"
               << input.positions_[marker] << "\t" << input.reference_alleles_[marker] << "\t";
        Eigen::VectorXd genotypes(input.keep_.size());
        for (std::size_t sample_index = 0; sample_index < input.keep_.size(); sample_index++) {
            const int sample = input.keep_[sample_index];
            if (!input.snp1_[marker][sample] || input.snp2_[marker][sample]) {
                const double value = input.snp1_[marker][sample] + input.snp2_[marker][sample];
                genotypes[sample_index] = input.first_alleles_[marker] == input.reference_alleles_[marker]
                                              ? value
                                              : 2.0 - value;
            } else {
                genotypes[sample_index] = input.mu_[marker];
            }
        }

        Eigen::VectorXd p_sub(population_count);
        for (int j = 0; j < population_count; j++) {
            p_sub[j] = genotypes.dot(input.design_.col(j)) * 0.5 / n_sub[j];
            output << p_sub[j] << "\t";
        }
        const double p_bar = p_sub.dot(n_sub) / n_bar_total;
        const Eigen::VectorXd centered_freq = p_sub.array() - p_bar;
        const double s_sq = (centered_freq.array() * centered_freq.array() * n_sub.array()).sum() /
                            ((population_count - 1.0) * n_bar);
        const Eigen::VectorXd h_sub = 2 * p_sub.array() * (1.0 - p_sub.array());
        const double h_bar = h_sub.dot(n_sub) / n_bar_total;
        const double d_buf = p_bar * (1.0 - p_bar) - (population_count - 1.0) * s_sq / population_count;
        const double component_a = (n_bar / n_c) * (s_sq - (1.0 / (n_bar - 1.0)) * (d_buf - 0.25 * h_bar));
        const double component_b = (n_bar / (n_bar - 1.0)) *
                                   (d_buf - (2 * n_bar - 1.0) * h_bar / (4 * n_bar));
        const double component_c = 0.5 * h_bar;
        output << component_a / (component_a + component_b + component_c) << std::endl;
    }
    output.close();
}

template void population::standardize_subpopulations<float>(
    Eigen::MatrixXf&, Vector<float>&, const Matrix<float>&,
    const std::vector<int>&, const std::vector<double>&, bool, bool, bool);
template void population::standardize_subpopulations<double>(
    Eigen::MatrixXf&, Vector<double>&, const Matrix<double>&,
    const std::vector<int>&, const std::vector<double>&, bool, bool, bool);
