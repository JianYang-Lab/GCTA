#include "data/individual/formats/GenotypeTextWriter.h"

#include "infra/Logger.h"
#include "infra/zfstream.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <ostream>
#include <string>
#include <vector>

void genotype_text_writer::write_x_mat(bool miss_with_mu, bool standardize, const Input& input,
                                       const std::string& output_prefix) {
    const int marker_count = input.include_.size();
    std::vector<double> marker_sd;
    if (standardize) {
        marker_sd.resize(marker_count);
        for (int j = 0; j < marker_count; j++) {
            const int marker = input.include_[j];
            marker_sd[j] = input.mu_[marker] * (1.0 - 0.5 * input.mu_[marker]);
            if (std::fabs(marker_sd[j]) < 1.0e-50) marker_sd[j] = 0.0;
            else marker_sd[j] = std::sqrt(1.0 / marker_sd[j]);
        }
    }

    const std::string output_file = output_prefix + ".xmat.gz";
    gzofstream output;
    output.open(output_file.c_str());
    if (!output.is_open()) LOGGER.e(0, "cannot open the file [" + output_file + "] to write.");
    LOGGER << "Saving the recoded genotype matrix to the file [" + output_file + "]." << std::endl;
    output << "FID IID ";
    for (int j = 0; j < marker_count; j++) output << input.snp_names_[input.include_[j]] << " ";
    output << std::endl;
    output << "Reference Allele ";
    for (int j = 0; j < marker_count; j++) output << input.reference_alleles_[input.include_[j]] << " ";
    output << std::endl;

    for (std::size_t i = 0; i < input.keep_.size(); i++) {
        const int sample = input.keep_[i];
        output << input.family_ids_[sample] << ' ' << input.individual_ids_[sample] << ' ';
        for (int j = 0; j < marker_count; j++) {
            const int marker = input.include_[j];
            bool valid;
            double value;
            if (input.dosage_mode_) {
                valid = input.dosage_[sample][marker] < 1e5;
                value = input.dosage_[sample][marker];
            } else {
                valid = !input.snp1_[marker][sample] || input.snp2_[marker][sample];
                value = input.snp1_[marker][sample] + input.snp2_[marker][sample];
            }
            if (valid) {
                if (input.first_alleles_[marker] != input.reference_alleles_[marker]) value = 2.0 - value;
                if (standardize) value = (value - input.mu_[marker]) * marker_sd[j];
                output << value << ' ';
            } else if (standardize) {
                output << "0 ";
            } else if (miss_with_mu) {
                output << input.mu_[marker] << ' ';
            } else {
                output << "NA ";
            }
        }
        output << std::endl;
    }
    output.close();
    LOGGER << "The recoded genotype matrix has been saved in the file [" + output_file + "] (in compressed text format)." << std::endl;
}

void genotype_text_writer::write_frequencies(const Input& input, const std::string& output_prefix) {
    const std::string output_file = output_prefix + ".freq";
    std::ofstream output(output_file);
    if (!output) LOGGER.e(0, "cannot open the file [" + output_file + "] to write.");
    LOGGER << "Writing allele frequencies of " << input.include_.size() << " SNPs to [" + output_file + "]." << std::endl;
    for (int marker : input.include_) {
        output << input.snp_names_[marker] << "\t" << input.reference_alleles_[marker] << "\t"
               << std::setprecision(15) << input.mu_[marker] * 0.5 << std::endl;
    }
    output.close();
    LOGGER << "Allele frequencies of " << input.include_.size() << " SNPs have been saved in the file [" + output_file + "]." << std::endl;
}
