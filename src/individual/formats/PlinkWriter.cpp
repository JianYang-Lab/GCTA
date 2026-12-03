#include "individual/formats/PlinkWriter.h"

#include "infra/Logger.h"

#include <bitset>
#include <fstream>
#include <ios>
#include <ostream>
#include <string>
#include <vector>

namespace {

void writeFam(const std::vector<PlinkWriter::Sample>& samples, const std::string& outputPrefix) {
    const std::string filename = outputPrefix + ".fam";
    std::ofstream output(filename);
    if (!output) LOGGER.e(0, "cannot open the fam file " + filename + " to save!");
    LOGGER << "Writing PLINK FAM file to [" + filename + "] ..." << std::endl;
    for (const auto& sample : samples) {
        output << sample.familyId << "\t" << sample.individualId << "\t" << sample.fatherId << "\t"
               << sample.motherId << "\t" << sample.sex << "\t" << sample.phenotype << std::endl;
    }
    output.close();
    LOGGER << samples.size() << " individuals to be saved to [" + filename + "]." << std::endl;
}

void writeBim(const std::vector<PlinkWriter::Marker>& markers, const std::string& outputPrefix) {
    const std::string filename = outputPrefix + ".bim";
    std::ofstream output(filename);
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    LOGGER << "Writing PLINK BIM file to [" + filename + "] ..." << std::endl;
    for (const auto& marker : markers) {
        output << marker.chromosome << "\t" << marker.name << "\t" << marker.geneticDistance << "\t"
               << marker.position << "\t" << marker.allele1 << "\t" << marker.allele2 << std::endl;
    }
    output.close();
    LOGGER << markers.size() << " SNPs to be saved to [" + filename + "]." << std::endl;
}

void writeBed(const PlinkWriter::Input& input, const std::string& outputPrefix) {
    const std::string filename = outputPrefix + ".bed";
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

    const std::size_t numInclude = input.include.size();
    const int numKeep = static_cast<int>(input.keep.size());
    for (std::size_t i = 0; i < numInclude; i++) {
        int position = 0;
        bits.reset();
        for (int j = 0; j < numKeep; j++) {
            const int marker = input.include[i];
            const int sample = input.keep[j];
            bits[position++] = !input.snp2[marker][sample];
            bits[position++] = !input.snp1[marker][sample];
            if (position > 7 || j == numKeep - 1) {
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

void PlinkWriter::write(const Input& input, const std::string& outputPrefix) {
    writeFam(input.samples, outputPrefix);
    writeBim(input.markers, outputPrefix);
    writeBed(input, outputPrefix);
}

void PlinkWriter::toHardCall(const DosageInput& input) {
    LOGGER << "Converting dosage data into PLINK binary PED format ... " << std::endl;
    input.snp1.resize(input.snpCount);
    input.snp2.resize(input.snpCount);
    for (int i = 0; i < input.snpCount; i++) {
        input.snp1[i].resize(input.individualCount);
        input.snp2[i].resize(input.individualCount);
    }
    for (int marker : input.include) {
        for (int sample : input.keep) {
            const double value = input.dosage[sample][marker];
            if (value > 1e5) {
                input.snp2[marker][sample] = false;
                input.snp1[marker][sample] = true;
            } else if (value >= 1.5) {
                input.snp1[marker][sample] = input.snp2[marker][sample] = true;
            } else if (value > 0.5) {
                input.snp2[marker][sample] = true;
                input.snp1[marker][sample] = false;
            } else if (value <= 0.5) {
                input.snp1[marker][sample] = input.snp2[marker][sample] = false;
            }
        }
    }
}
