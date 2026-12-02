#include "analysis/grm/DenseGRM.h"

#include "infra/Logger.h"
#include "infra/zfstream.h"

#include <fstream>
#include <ios>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

DenseGRM::MatrixData readBinary(const std::string& inputPrefix, int sampleCount, bool skipCounts) {
    const std::string matrixFilename = inputPrefix + ".grm.bin";
    std::ifstream matrixFile(matrixFilename, std::ios::in | std::ios::binary);
    if (!matrixFile.is_open()) LOGGER.e(0, "cannot open the file [" + matrixFilename + "] to read.");

    DenseGRM::MatrixData data;
    data.matrix.resize(sampleCount, sampleCount);
    LOGGER << "Reading the GRM from [" + matrixFilename + "]." << std::endl;
    float value = 0.0;
    for (int i = 0; i < sampleCount; i++) {
        for (int j = 0; j <= i; j++) {
            if (!matrixFile.read(reinterpret_cast<char*>(&value), sizeof(float))) {
                LOGGER.e(0, "Is the size of the [" + matrixFilename + "] file incorrect?");
            }
            data.matrix(j, i) = data.matrix(i, j) = value;
        }
    }
    matrixFile.close();

    if (!skipCounts) {
        const std::string countFilename = inputPrefix + ".grm.N.bin";
        std::ifstream countFile(countFilename, std::ios::in | std::ios::binary);
        if (!countFile.is_open()) LOGGER.e(0, "cannot open the file [" + countFilename + "] to read.");
        data.counts.resize(sampleCount, sampleCount);
        LOGGER << "Reading the number of SNPs for the GRM from [" + countFilename + "]." << std::endl;
        value = 0.0;
        for (int i = 0; i < sampleCount; i++) {
            for (int j = 0; j <= i; j++) {
                if (!countFile.read(reinterpret_cast<char*>(&value), sizeof(float))) {
                    LOGGER.e(0, "Is the size of the [" + countFilename + "] file incorrect?");
                }
                data.counts(j, i) = data.counts(i, j) = value;
            }
        }
        countFile.close();
    }
    LOGGER << "GRM for " << sampleCount << " individuals are included from [" + matrixFilename + "]." << std::endl;
    return data;
}

DenseGRM::MatrixData readGzip(const std::string& inputPrefix, int sampleCount, bool withinFamily) {
    const std::string matrixFilename = inputPrefix + ".grm.gz";
    gzifstream matrixFile;
    matrixFile.open(matrixFilename.c_str());
    if (!matrixFile.is_open()) LOGGER.e(0, "cannot open the file [" + matrixFilename + "] to read.");

    const int maxLineLength = 1000;
    char line_buffer[maxLineLength];
    long first = 0;
    long second = 0;
    long lineCount = 0;
    double value = 0.0;
    double count = 0.0;
    const std::string error = "failed to read [" + matrixFilename + "]. The format of the GRM file has been changed?\nError occurs in line:\n";
    LOGGER << "Reading the GRM from [" + matrixFilename + "]." << std::endl;
    DenseGRM::MatrixData data;
    data.matrix.resize(sampleCount, sampleCount);
    data.counts.resize(sampleCount, sampleCount);
    while (true) {
        matrixFile.getline(line_buffer, maxLineLength, '\n');
        if (matrixFile.fail() || !matrixFile.good()) break;
        std::stringstream line(line_buffer);
        if (!(line >> first)) LOGGER.e(0, error + line_buffer);
        if (!(line >> second)) LOGGER.e(0, error + line_buffer);
        if (!(line >> count)) LOGGER.e(0, error + line_buffer);
        if (!(line >> value)) LOGGER.e(0, error + line_buffer);
        if (first < second || first > sampleCount || second > sampleCount) LOGGER.e(0, error + line_buffer);
        if (count == 0) LOGGER << "Warning: " << line_buffer << std::endl;
        data.counts(first - 1, second - 1) = data.counts(second - 1, first - 1) = count;
        data.matrix(first - 1, second - 1) = data.matrix(second - 1, first - 1) = value;
        lineCount++;
        std::string extra;
        if (line >> extra) LOGGER.e(0, error + line_buffer);
    }
    matrixFile.close();
    if (!withinFamily && lineCount != static_cast<long>(sampleCount) * (sampleCount + 1) * 0.5) {
        std::stringstream message;
        message << "there are " << lineCount << " lines in the [" << matrixFilename << "] file. The expected number of lines is "
                << static_cast<long>(sampleCount * (sampleCount + 1) * 0.5) << "." << std::endl;
        LOGGER.e(0, message.str());
    }
    LOGGER << "GRM for " << sampleCount << " individuals are included from [" + matrixFilename + "]." << std::endl;
    return data;
}

} // namespace

DenseGRM::MatrixData DenseGRM::read(const std::string& inputPrefix, int sampleCount, bool binary,
                                    bool skipCounts, bool withinFamily) {
    return binary ? readBinary(inputPrefix, sampleCount, skipCounts)
                  : readGzip(inputPrefix, sampleCount, withinFamily);
}

void DenseGRM::write(const Output& output, const std::string& outputPrefix, bool binary) {
    std::string grmFile;
    if (binary) {
        grmFile = outputPrefix + ".grm.bin";
        std::fstream matrixFile(grmFile, std::ios::out | std::ios::binary);
        if (!matrixFile) LOGGER.e(0, "cannot open the file [" + grmFile + "] to write.");
        float value = 0.0;
        for (int i = 0; i < static_cast<int>(output.keep.size()); i++) {
            for (int j = 0; j <= i; j++) {
                value = static_cast<float>(output.matrix(i, j));
                matrixFile.write(reinterpret_cast<char*>(&value), sizeof(float));
            }
        }
        matrixFile.close();
        LOGGER << "GRM of " << output.keep.size() << " individuals has been saved in the file [" + grmFile + "] (in binary format)." << std::endl;

        const std::string countFile = outputPrefix + ".grm.N.bin";
        std::fstream countStream(countFile, std::ios::out | std::ios::binary);
        if (!countStream) LOGGER.e(0, "cannot open the file [" + countFile + "] to write.");
        value = 0.0;
        for (int i = 0; i < static_cast<int>(output.keep.size()); i++) {
            for (int j = 0; j <= i; j++) {
                value = static_cast<float>(output.counts(i, j));
                countStream.write(reinterpret_cast<char*>(&value), sizeof(float));
            }
        }
        countStream.close();
        LOGGER << "Number of SNPs to calculate the genetic relationship between each pair of individuals has been saved in the file [" + countFile + "] (in binary format)." << std::endl;
    } else {
        grmFile = outputPrefix + ".grm.gz";
        gzofstream matrixFile;
        matrixFile.open(grmFile.c_str());
        if (!matrixFile.is_open()) LOGGER.e(0, "cannot open the file [" + grmFile + "] to write.");
        LOGGER << "Saving the genetic relationship matrix to the file [" + grmFile + "] (in compressed text format)." << std::endl;
        matrixFile.setf(std::ios::scientific);
        matrixFile.precision(6);
        for (int i = 0; i < static_cast<int>(output.keep.size()); i++) {
            if (output.counts.rows() > 0) {
                matrixFile.setf(std::ios::scientific);
                matrixFile.precision(6);
                for (int j = 0; j <= i; j++) {
                    matrixFile << i + 1 << '\t' << j + 1 << '\t' << output.counts(i, j) << '\t'
                               << output.matrix(i, j) << std::endl;
                }
            } else {
                for (int j = 0; j <= i; j++) {
                    matrixFile << i + 1 << '\t' << j + 1 << "\t0\t" << output.matrix(i, j) << std::endl;
                }
            }
        }
        matrixFile.close();
        LOGGER << "The genetic relationship matrix has been saved in the file [" + grmFile + "] (in compressed text format)." << std::endl;
    }

    const std::string idFile = outputPrefix + ".grm.id";
    std::ofstream ids(idFile);
    if (!ids) LOGGER.e(0, "cannot open the file [" + idFile + "] to write.");
    for (int sample : output.keep) ids << output.familyIds[sample] + "\t" + output.individualIds[sample] << std::endl;
    ids.close();
    LOGGER << "IDs for the GRM file [" + grmFile + "] have been saved in the file [" + idFile + "]." << std::endl;
}
