#include "infra/numeric_backend.h"

#include "analysis/pca/PCA.h"

#include "infra/Logger.h"

#include <Eigen/Eigenvalues>

#include <fstream>
#include <ostream>
#include <string>
#include <vector>

void pca::write(const Eigen::MatrixXd& matrix,
                const std::vector<std::string>& family_ids,
                const std::vector<std::string>& individual_ids,
                const std::vector<int>& keep, const std::string& output_prefix,
                int output_count) {
    const int num_indi = keep.size();
    LOGGER << "\nPerforming principal component analysis ..." << std::endl;
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(matrix.cast<double>());
    const Eigen::MatrixXd eigenvectors = solver.eigenvectors();
    const Eigen::VectorXd eigenvalues = solver.eigenvalues();

    const std::string value_file = output_prefix + ".eigenval";
    std::ofstream values(value_file);
    if (!values) LOGGER.e(0, "cannot open the file [" + value_file + "] to read.");
    for (int i = num_indi - 1; i >= 0; i--) values << eigenvalues(i) << std::endl;
    values.close();
    LOGGER << "Eigenvalues of " << num_indi << " individuals have been saved in [" + value_file + "]." << std::endl;

    const std::string vector_file = output_prefix + ".eigenvec";
    std::ofstream vectors(vector_file);
    if (!vectors) LOGGER.e(0, "cannot open the file [" + vector_file + "] to read.");
    if (output_count > num_indi) output_count = num_indi;
    for (int i = 0; i < num_indi; i++) {
        vectors << family_ids[keep[i]] << " " << individual_ids[keep[i]];
        for (int j = num_indi - 1; j >= num_indi - output_count; j--) vectors << " " << eigenvectors(i, j);
        vectors << std::endl;
    }
    vectors.close();
    LOGGER << "The first " << output_count << " eigenvectors of " << num_indi << " individuals have been saved in [" + vector_file + "]." << std::endl;
}
