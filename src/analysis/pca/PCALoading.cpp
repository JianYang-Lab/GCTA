#include "infra/numeric_backend.h"

#include "analysis/pca/PCALoading.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <vector>

void PCALoading::write(const Input& input, const std::string& outputPrefix) {
    const int markerCount = input.include.size();
    const int eigenCount = input.eigenvalues.size();
    const int sampleCount = input.keep.size();
    Eigen::VectorXd inverseEigenvalues(eigenCount);
    for (int i = 0; i < eigenCount; i++) inverseEigenvalues[i] = 1.0 / (input.eigenvalues[i] * markerCount);

    LOGGER << "\nCalculating PC loadings of SNPs..." << std::endl;
    Eigen::MatrixXd loadings(markerCount, eigenCount);
    for (int j = 0; j < markerCount; j++) {
        const int marker = input.include[j];
        Eigen::VectorXd genotypes(sampleCount);
        for (int i = 0; i < sampleCount; i++) {
            const int sample = input.keep[i];
            if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                const double value = input.snp1[marker][sample] + input.snp2[marker][sample];
                genotypes[i] = input.firstAlleles[marker] == input.referenceAlleles[marker]
                                   ? value - input.mu[marker]
                                   : 2.0 - value - input.mu[marker];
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
    if (!output) LOGGER.e(0, "cannot open the file [" + outputFile + "] to write.");
    output << "SNP\tA1\tA2\tmu";
    for (int i = 0; i < eigenCount; i++) output << "\tpc" << i + 1 << "_loading";
    output << std::endl;
    for (int i = 0; i < markerCount; i++) {
        const int marker = input.include[i];
        output << input.snpNames[marker] << "\t" << input.referenceAlleles[marker] << "\t"
               << input.otherAlleles[marker] << "\t" << input.mu[marker];
        for (int j = 0; j < eigenCount; j++) output << "\t" << loadings(i, j);
        output << "\n";
    }
    output.close();
}

std::vector<double> PCALoading::readEigenvalues(
    std::ifstream& input, int expectedCount, const std::string& eigenvalFile,
    const std::string& eigenvecFile) {
    LOGGER << "\nReading eigenvalues from [" + eigenvalFile + "]." << std::endl;
    std::vector<double> values;
    double eigenvalue = 0.0;
    int eigenval_num = 0;
    while (input && eigenval_num < expectedCount) {
        input >> eigenvalue;
        if (eigenvalue > 1e10 || eigenvalue < 1e-10) LOGGER.e(0, "invalid eigenvalue in the file [" + eigenvalFile + "].");
        values.push_back(eigenvalue);
        eigenval_num++;
    }
    if (expectedCount != eigenval_num) LOGGER.e(0, "inconsistent numbers of eigenvalues and eigenvectors in the files [" + eigenvalFile + "] and [" + eigenvecFile + "]");
    LOGGER << eigenval_num << " eigenvalues are read from [" + eigenvalFile + "]" << std::endl;
    return values;
}

template <typename Scalar>
void PCALoading::alignEigenvectors(
    Matrix<Scalar>& destination, const std::vector<std::string>& ids,
    const std::vector<std::vector<std::string>>& rows,
    const std::map<std::string, int>& sampleRows) {
    const int eigenvectorCount = destination.rows();
    for (int i = 0; i < static_cast<int>(ids.size()); i++) {
        const std::map<std::string, int>::const_iterator iter =
            sampleRows.find(ids[i]);
        if (iter == sampleRows.end()) continue;
        for (int j = 0; j < eigenvectorCount; j++) {
            destination(j, iter->second) =
                static_cast<Scalar>(std::atof(rows[i][j].c_str()));
        }
    }
}

template void PCALoading::alignEigenvectors<float>(
    Matrix<float>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&);
template void PCALoading::alignEigenvectors<double>(
    Matrix<double>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&);
