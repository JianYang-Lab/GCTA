#include "data/individual/formats/PlinkWriter.h"

#include "infra/Logger.h"

#include <algorithm>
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
               << sample.mother_id_ << "\t" << sample.sex_ << "\t" << sample.phenotype_ << '\n';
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
               << marker.position_ << "\t" << marker.allele1_ << "\t" << marker.allele2_ << '\n';
    }
    output.close();
    LOGGER << markers.size() << " SNPs to be saved to [" + filename + "]." << std::endl;
}

void write_bed(const plink_writer::Input& input, const std::string& output_prefix) {
    const std::string filename = output_prefix + ".bed";
    std::fstream output(filename, std::ios::out | std::ios::binary);
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    LOGGER << "Writing genotypes to PLINK BED file [" + filename + "] ..." << std::endl;

    // SNP-major magic: 0x6c, 0x1b, then the mode byte 0x01.
    const char magic[3] = {0x6c, 0x1b, 0x01};
    output.write(magic, sizeof(magic));

    const std::size_t num_include = input.include_.size();
    const int num_keep = static_cast<int>(input.keep_.size());
    // Samples are packed four to a byte; a chunk holds whole marker rows and
    // is flushed rarely, which keeps the byte sequence of the per-byte writes.
    constexpr std::size_t MAX_CHUNK_BYTES = 1 << 22;
    std::vector<char> chunk;
    chunk.reserve(MAX_CHUNK_BYTES);
    const auto flush = [&]() {
        if (chunk.empty()) return;
        output.write(chunk.data(), static_cast<std::streamsize>(chunk.size()));
        chunk.clear();
    };
    for (std::size_t i = 0; i < num_include; i++) {
        const int marker = input.include_[i];
        for (int j = 0; j < num_keep; j += 4) {
            const int stop = std::min(j + 4, num_keep);
            unsigned int packed = 0;
            for (int k = j; k < stop; k++) {
                const int sample = input.keep_[k];
                if (!input.snp2_[marker][sample]) packed |= 1u << (2 * (k - j));
                if (!input.snp1_[marker][sample]) packed |= 1u << (2 * (k - j) + 1);
            }
            chunk.push_back(static_cast<char>(packed));
        }
        if (chunk.size() >= MAX_CHUNK_BYTES || i + 1 == num_include) flush();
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
