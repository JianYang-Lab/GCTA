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

void pca_loading::write(const Input& input, const std::string& output_prefix) {
    const int marker_count = input.include_.size();
    const int eigen_count = input.eigenvalues_.size();
    const int sample_count = input.keep_.size();
    Eigen::VectorXd inverse_eigenvalues(eigen_count);
    for (int i = 0; i < eigen_count; i++) inverse_eigenvalues[i] = 1.0 / (input.eigenvalues_[i] * marker_count);

    LOGGER << "\nCalculating PC loadings of SNPs..." << std::endl;
    Eigen::MatrixXd loadings(marker_count, eigen_count);
    #pragma omp parallel
    {
        const numeric_backend::ScopedSingleThreadBlas blas_guard;
        Eigen::VectorXd genotypes(sample_count);

        #pragma omp for schedule(static)
        for (int j = 0; j < marker_count; j++) {
            const int marker = input.include_[j];
            for (int i = 0; i < sample_count; i++) {
                const int sample = input.keep_[i];
                if (!input.snp1_[marker][sample] || input.snp2_[marker][sample]) {
                    const double value = input.snp1_[marker][sample] + input.snp2_[marker][sample];
                    genotypes[i] = input.first_alleles_[marker] == input.reference_alleles_[marker]
                                       ? value - input.mu_[marker]
                                       : 2.0 - value - input.mu_[marker];
                } else {
                    genotypes[i] = 0.0;
                }
            }
            genotypes = genotypes.array() / std::sqrt(input.mu_[marker] * (1.0 - 0.5 * input.mu_[marker]));
            loadings.row(j) = (input.eigenvectors_ * genotypes).array() * inverse_eigenvalues.array();
        }
    }

    const std::string output_file = output_prefix + ".pcl";
    LOGGER << "\nSaving the PC loadings of " << marker_count << " SNPs to [" + output_file + "] ..." << std::endl;
    std::ofstream output(output_file);
    if (!output) LOGGER.e(0, "cannot open the file [" + output_file + "] to write.");
    output << "SNP\tA1\tA2\tmu";
    for (int i = 0; i < eigen_count; i++) output << "\tpc" << i + 1 << "_loading";
    output << std::endl;
    for (int i = 0; i < marker_count; i++) {
        const int marker = input.include_[i];
        output << input.snp_names_[marker] << "\t" << input.reference_alleles_[marker] << "\t"
               << input.other_alleles_[marker] << "\t" << input.mu_[marker];
        for (int j = 0; j < eigen_count; j++) output << "\t" << loadings(i, j);
        output << "\n";
    }
    output.close();
}

std::vector<double> pca_loading::read_eigenvalues(
    std::ifstream& input, int expected_count, const std::string& eigenval_file,
    const std::string& eigenvec_file) {
    LOGGER << "\nReading eigenvalues from [" + eigenval_file + "]." << std::endl;
    std::vector<double> values;
    double eigenvalue = 0.0;
    int eigenval_num = 0;
    while (input && eigenval_num < expected_count) {
        input >> eigenvalue;
        if (eigenvalue > 1e10 || eigenvalue < 1e-10) LOGGER.e(0, "invalid eigenvalue in the file [" + eigenval_file + "].");
        values.push_back(eigenvalue);
        eigenval_num++;
    }
    if (expected_count != eigenval_num) LOGGER.e(0, "inconsistent numbers of eigenvalues and eigenvectors in the files [" + eigenval_file + "] and [" + eigenvec_file + "]");
    LOGGER << eigenval_num << " eigenvalues are read from [" + eigenval_file + "]" << std::endl;
    return values;
}

template <typename Scalar>
void pca_loading::align_eigenvectors(
    Matrix<Scalar>& destination, const std::vector<std::string>& ids,
    const std::vector<std::vector<std::string>>& rows,
    const std::map<std::string, int>& sample_rows) {
    const int eigenvector_count = destination.rows();
    for (std::size_t i = 0; i < ids.size(); i++) {
        const std::map<std::string, int>::const_iterator iter =
            sample_rows.find(ids[i]);
        if (iter == sample_rows.end()) continue;
        for (int j = 0; j < eigenvector_count; j++) {
            destination(j, iter->second) =
                static_cast<Scalar>(std::atof(rows[i][j].c_str()));
        }
    }
}

template void pca_loading::align_eigenvectors<float>(
    Matrix<float>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&);
template void pca_loading::align_eigenvectors<double>(
    Matrix<double>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&);
