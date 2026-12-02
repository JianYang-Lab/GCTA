#include "individual/formats/GenotypeTextWriter.h"

#include "infra/Logger.h"
#include "infra/zfstream.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <ostream>
#include <string>
#include <vector>

void GenotypeTextWriter::writeXMat(bool missWithMu, bool standardize, const Input& input,
                                   const std::string& outputPrefix) {
    const int markerCount = input.include.size();
    std::vector<double> markerSd;
    if (standardize) {
        markerSd.resize(markerCount);
        for (int j = 0; j < markerCount; j++) {
            const int marker = input.include[j];
            markerSd[j] = input.mu[marker] * (1.0 - 0.5 * input.mu[marker]);
            if (std::fabs(markerSd[j]) < 1.0e-50) markerSd[j] = 0.0;
            else markerSd[j] = std::sqrt(1.0 / markerSd[j]);
        }
    }

    const std::string outputFile = outputPrefix + ".xmat.gz";
    gzofstream output;
    output.open(outputFile.c_str());
    if (!output.is_open()) LOGGER.e(0, "cannot open the file [" + outputFile + "] to write.");
    LOGGER << "Saving the recoded genotype matrix to the file [" + outputFile + "]." << std::endl;
    output << "FID IID ";
    for (int j = 0; j < markerCount; j++) output << input.snpNames[input.include[j]] << " ";
    output << std::endl;
    output << "Reference Allele ";
    for (int j = 0; j < markerCount; j++) output << input.referenceAlleles[input.include[j]] << " ";
    output << std::endl;

    for (int i = 0; i < static_cast<int>(input.keep.size()); i++) {
        const int sample = input.keep[i];
        output << input.familyIds[sample] << ' ' << input.individualIds[sample] << ' ';
        for (int j = 0; j < markerCount; j++) {
            const int marker = input.include[j];
            bool valid;
            double value;
            if (input.dosageMode) {
                valid = input.dosage[sample][marker] < 1e5;
                value = input.dosage[sample][marker];
            } else {
                valid = !input.snp1[marker][sample] || input.snp2[marker][sample];
                value = input.snp1[marker][sample] + input.snp2[marker][sample];
            }
            if (valid) {
                if (input.firstAlleles[marker] != input.referenceAlleles[marker]) value = 2.0 - value;
                if (standardize) value = (value - input.mu[marker]) * markerSd[j];
                output << value << ' ';
            } else if (standardize) {
                output << "0 ";
            } else if (missWithMu) {
                output << input.mu[marker] << ' ';
            } else {
                output << "NA ";
            }
        }
        output << std::endl;
    }
    output.close();
    LOGGER << "The recoded genotype matrix has been saved in the file [" + outputFile + "] (in compressed text format)." << std::endl;
}

void GenotypeTextWriter::writeFrequencies(const Input& input, const std::string& outputPrefix) {
    const std::string outputFile = outputPrefix + ".freq";
    std::ofstream output(outputFile);
    if (!output) LOGGER.e(0, "cannot open the file [" + outputFile + "] to write.");
    LOGGER << "Writing allele frequencies of " << input.include.size() << " SNPs to [" + outputFile + "]." << std::endl;
    for (int marker : input.include) {
        output << input.snpNames[marker] << "\t" << input.referenceAlleles[marker] << "\t"
               << std::setprecision(15) << input.mu[marker] * 0.5 << std::endl;
    }
    output.close();
    LOGGER << "Allele frequencies of " << input.include.size() << " SNPs have been saved in the file [" + outputFile + "]." << std::endl;
}
