#include "infra/numeric_backend.h"

#include "analysis/pca/PCA.h"

#include "infra/Logger.h"

#include <Eigen/Eigenvalues>

#include <fstream>
#include <ostream>
#include <string>
#include <vector>

void PCA::write(const Eigen::MatrixXd& matrix,
                const std::vector<std::string>& familyIds,
                const std::vector<std::string>& individualIds,
                const std::vector<int>& keep, const std::string& outputPrefix,
                int outputCount) {
    const int num_indi = keep.size();
    LOGGER << "\nPerforming principal component analysis ..." << std::endl;
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(matrix.cast<double>());
    const Eigen::MatrixXd eigenvectors = solver.eigenvectors();
    const Eigen::VectorXd eigenvalues = solver.eigenvalues();

    const std::string valueFile = outputPrefix + ".eigenval";
    std::ofstream values(valueFile);
    if (!values) LOGGER.e(0, "cannot open the file [" + valueFile + "] to read.");
    for (int i = num_indi - 1; i >= 0; i--) values << eigenvalues(i) << std::endl;
    values.close();
    LOGGER << "Eigenvalues of " << num_indi << " individuals have been saved in [" + valueFile + "]." << std::endl;

    const std::string vectorFile = outputPrefix + ".eigenvec";
    std::ofstream vectors(vectorFile);
    if (!vectors) LOGGER.e(0, "cannot open the file [" + vectorFile + "] to read.");
    if (outputCount > num_indi) outputCount = num_indi;
    for (int i = 0; i < num_indi; i++) {
        vectors << familyIds[keep[i]] << " " << individualIds[keep[i]];
        for (int j = num_indi - 1; j >= num_indi - outputCount; j--) vectors << " " << eigenvectors(i, j);
        vectors << std::endl;
    }
    vectors.close();
    LOGGER << "The first " << outputCount << " eigenvectors of " << num_indi << " individuals have been saved in [" + vectorFile + "]." << std::endl;
}
