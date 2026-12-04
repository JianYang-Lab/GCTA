#include "data/individual/formats/PlinkWriter.h"

#include "infra/Logger.h"

#include <bitset>
#include <fstream>
#include <ios>
#include <ostream>
#include <string>
#include <vector>

namespace {

void write_fam(const std::vector<plink_writer::Sample>& samples, const std::string& output_prefix) {
    const std::string filename = output_prefix + ".fam";
    std::ofstream output(filename);
    if (!output) LOGGER.e(0, "cannot open the fam file " + filename + " to save!");
    LOGGER << "Writing PLINK FAM file to [" + filename + "] ..." << std::endl;
    for (const auto& sample : samples) {
        output << sample.family_id_ << "\t" << sample.individual_id_ << "\t" << sample.father_id_ << "\t"
               << sample.mother_id_ << "\t" << sample.sex_ << "\t" << sample.phenotype_ << std::endl;
    }
    output.close();
    LOGGER << samples.size() << " individuals to be saved to [" + filename + "]." << std::endl;
}

void write_bim(const std::vector<plink_writer::Marker>& markers, const std::string& output_prefix) {
    const std::string filename = output_prefix + ".bim";
    std::ofstream output(filename);
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    LOGGER << "Writing PLINK BIM file to [" + filename + "] ..." << std::endl;
    for (const auto& marker : markers) {
        output << marker.chromosome_ << "\t" << marker.name_ << "\t" << marker.genetic_distance_ << "\t"
               << marker.position_ << "\t" << marker.allele1_ << "\t" << marker.allele2_ << std::endl;
    }
    output.close();
    LOGGER << markers.size() << " SNPs to be saved to [" + filename + "]." << std::endl;
}

void write_bed(const plink_writer::Input& input, const std::string& output_prefix) {
    const std::string filename = output_prefix + ".bed";
    std::fstream output(filename, std::ios::out | std::ios::binary);
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    LOGGER << "Writing genotypes to PLINK BED file [" + filename + "] ..." << std::endl;

    std::bitset<8> bits;
    char byte[1];
    bits.set(2);
    bits.set(3);
    bits.set(5);
    bits.set(6);
    byte[0] = static_cast<char>(bits.to_ulong());
    output.write(byte, 1);
    bits.reset();
    bits.set(0);
    bits.set(1);
    bits.set(3);
    bits.set(4);
    byte[0] = static_cast<char>(bits.to_ulong());
    output.write(byte, 1);
    bits.reset();
    bits.set(0);
    byte[0] = static_cast<char>(bits.to_ulong());
    output.write(byte, 1);

    const std::size_t num_include = input.include_.size();
    const int num_keep = static_cast<int>(input.keep_.size());
    for (std::size_t i = 0; i < num_include; i++) {
        int position = 0;
        bits.reset();
        for (int j = 0; j < num_keep; j++) {
            const int marker = input.include_[i];
            const int sample = input.keep_[j];
            bits[position++] = !input.snp2_[marker][sample];
            bits[position++] = !input.snp1_[marker][sample];
            if (position > 7 || j == num_keep - 1) {
                byte[0] = static_cast<char>(bits.to_ulong());
                output.write(byte, 1);
                position = 0;
                bits.reset();
            }
        }
    }
    output.close();
}

} // namespace

void plink_writer::write(const Input& input, const std::string& output_prefix) {
    write_fam(input.samples_, output_prefix);
    write_bim(input.markers_, output_prefix);
    write_bed(input, output_prefix);
}

void plink_writer::to_hard_call(const DosageInput& input) {
    LOGGER << "Converting dosage data into PLINK binary PED format ... " << std::endl;
    input.snp1_.resize(input.snp_count_);
    input.snp2_.resize(input.snp_count_);
    for (int i = 0; i < input.snp_count_; i++) {
        input.snp1_[i].resize(input.individual_count_);
        input.snp2_[i].resize(input.individual_count_);
    }
    for (int marker : input.include_) {
        for (int sample : input.keep_) {
            const double value = input.dosage_[sample][marker];
            if (value > 1e5) {
                input.snp2_[marker][sample] = false;
                input.snp1_[marker][sample] = true;
            } else if (value >= 1.5) {
                input.snp1_[marker][sample] = input.snp2_[marker][sample] = true;
            } else if (value > 0.5) {
                input.snp2_[marker][sample] = true;
                input.snp1_[marker][sample] = false;
            } else if (value <= 0.5) {
                input.snp1_[marker][sample] = input.snp2_[marker][sample] = false;
            }
        }
    }
}
