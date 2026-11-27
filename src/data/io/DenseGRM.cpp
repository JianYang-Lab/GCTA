#include "data/io/DenseGRM.h"

#include "infra/Logger.h"
#include "infra/io/zfstream.h"

#include <fstream>
#include <string>
#include <vector>

void DenseGRM::write(const Output &output, const std::string &outputPrefix, bool binary) {
    std::string grmFile;
    if(binary) {
        grmFile = outputPrefix + ".grm.bin";
        std::fstream matrixFile(grmFile, std::ios::out | std::ios::binary);
        if(!matrixFile) LOGGER.e(0, "cannot open the file [" + grmFile + "] to write.");
        float value = 0.0;
        for(int i = 0; i < static_cast<int>(output.keep.size()); i++) {
            for(int j = 0; j <= i; j++) {
                value = static_cast<float>(output.matrix(i, j));
                matrixFile.write(reinterpret_cast<char *>(&value), sizeof(float));
            }
        }
        matrixFile.close();
        LOGGER << "GRM of " << output.keep.size() << " individuals has been saved in the file [" + grmFile + "] (in binary format)." << std::endl;

        const std::string countFile = outputPrefix + ".grm.N.bin";
        std::fstream countStream(countFile, std::ios::out | std::ios::binary);
        if(!countStream) LOGGER.e(0, "cannot open the file [" + countFile + "] to write.");
        value = 0.0;
        for(int i = 0; i < static_cast<int>(output.keep.size()); i++) {
            for(int j = 0; j <= i; j++) {
                value = static_cast<float>(output.counts(i, j));
                countStream.write(reinterpret_cast<char *>(&value), sizeof(float));
            }
        }
        countStream.close();
        LOGGER << "Number of SNPs to calculate the genetic relationship between each pair of individuals has been saved in the file [" + countFile + "] (in binary format)." << std::endl;
    } else {
        grmFile = outputPrefix + ".grm.gz";
        gzofstream matrixFile;
        matrixFile.open(grmFile.c_str());
        if(!matrixFile.is_open()) LOGGER.e(0, "cannot open the file [" + grmFile + "] to write.");
        LOGGER << "Saving the genetic relationship matrix to the file [" + grmFile + "] (in compressed text format)." << std::endl;
        matrixFile.setf(std::ios::scientific);
        matrixFile.precision(6);
        for(int i = 0; i < static_cast<int>(output.keep.size()); i++) {
            if(output.counts.rows() > 0) {
                matrixFile.setf(std::ios::scientific);
                matrixFile.precision(6);
                for(int j = 0; j <= i; j++) {
                    matrixFile << i + 1 << '\t' << j + 1 << '\t' << output.counts(i, j) << '\t'
                               << output.matrix(i, j) << std::endl;
                }
            } else {
                for(int j = 0; j <= i; j++) {
                    matrixFile << i + 1 << '\t' << j + 1 << "\t0\t" << output.matrix(i, j) << std::endl;
                }
            }
        }
        matrixFile.close();
        LOGGER << "The genetic relationship matrix has been saved in the file [" + grmFile + "] (in compressed text format)." << std::endl;
    }

    const std::string idFile = outputPrefix + ".grm.id";
    std::ofstream ids(idFile);
    if(!ids) LOGGER.e(0, "cannot open the file [" + idFile + "] to write.");
    for(int sample : output.keep) ids << output.familyIds[sample] + "\t" + output.individualIds[sample] << std::endl;
    ids.close();
    LOGGER << "IDs for the GRM file [" + grmFile + "] have been saved in the file [" + idFile + "]." << std::endl;
}
