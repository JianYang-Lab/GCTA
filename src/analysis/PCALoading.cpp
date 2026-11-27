#include "infra/cpu.h"

#include "analysis/PCALoading.h"

#include "infra/Logger.h"

#include <cmath>
#include <fstream>
#include <string>
#include <vector>

void PCALoading::write(const Input &input, const std::string &outputPrefix) {
    const int markerCount = input.include.size();
    const int eigenCount = input.eigenvalues.size();
    const int sampleCount = input.keep.size();
    Eigen::VectorXd inverseEigenvalues(eigenCount);
    for(int i = 0; i < eigenCount; i++) inverseEigenvalues[i] = 1.0 / (input.eigenvalues[i] * markerCount);

    LOGGER << "\nCalculating PC loadings of SNPs..." << std::endl;
    Eigen::MatrixXd loadings(markerCount, eigenCount);
    for(int j = 0; j < markerCount; j++) {
        const int marker = input.include[j];
        Eigen::VectorXd genotypes(sampleCount);
        for(int i = 0; i < sampleCount; i++) {
            const int sample = input.keep[i];
            if(!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                const double value = input.snp1[marker][sample] + input.snp2[marker][sample];
                genotypes[i] = input.firstAlleles[marker] == input.referenceAlleles[marker]
                    ? value - input.mu[marker] : 2.0 - value - input.mu[marker];
            } else {
                genotypes[i] = 0.0;
            }
        }
        genotypes = genotypes.array() / std::sqrt(input.mu[marker] * (1.0 - 0.5 * input.mu[marker]));
        loadings.row(j) = (input.eigenvectors * genotypes).array() * inverseEigenvalues.array();
    }

    const std::string outputFile = outputPrefix + ".pcl";
    LOGGER << "\nSaving the PC loadings of " << markerCount << " SNPs to [" + outputFile + "] ..." << std::endl;
    std::ofstream output(outputFile);
    if(!output) LOGGER.e(0, "cannot open the file [" + outputFile + "] to write.");
    output << "SNP\tA1\tA2\tmu";
    for(int i = 0; i < eigenCount; i++) output << "\tpc" << i + 1 << "_loading";
    output << std::endl;
    for(int i = 0; i < markerCount; i++) {
        const int marker = input.include[i];
        output << input.snpNames[marker] << "\t" << input.referenceAlleles[marker] << "\t"
               << input.otherAlleles[marker] << "\t" << input.mu[marker];
        for(int j = 0; j < eigenCount; j++) output << "\t" << loadings(i, j);
        output << "\n";
    }
    output.close();
}
