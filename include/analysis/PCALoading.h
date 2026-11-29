#ifndef PCA_LOADING_H
#define PCA_LOADING_H

#include <Eigen/Dense>

#include <fstream>
#include <map>
#include <string>
#include <vector>

namespace PCALoading {
    struct Input {
        const std::vector<int> &include;
        const std::vector<int> &keep;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        const std::vector<std::string> &firstAlleles;
        const std::vector<std::string> &referenceAlleles;
        const std::vector<std::string> &otherAlleles;
        const std::vector<std::string> &snpNames;
        const std::vector<double> &mu;
        const Eigen::MatrixXd &eigenvectors;
        const std::vector<double> &eigenvalues;
    };

    void write(const Input &input, const std::string &outputPrefix);

    // Reads at most expectedCount values from the already opened eigenvalue
    // stream and returns them. An unreadable value leaves the previous value in
    // the reused buffer, as the legacy loop did, while a token parsed as zero is
    // reported as an invalid eigenvalue.
    std::vector<double> readEigenvalues(std::ifstream &input, int expectedCount,
                                        const std::string &eigenvalFile,
                                        const std::string &eigenvecFile);

    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    // destination is neither resized nor initialized. Only columns whose
    // FID:IID is in sampleRows are assigned, in keep row order, so unmatched
    // cells keep whatever the caller left there. Records are visited in file
    // order: unknown IDs are skipped, a later duplicate overwrites an earlier
    // one, and values are converted with atof.
    template<typename Scalar>
    void alignEigenvectors(Matrix<Scalar> &destination,
                           const std::vector<std::string> &ids,
                           const std::vector<std::vector<std::string>> &rows,
                           const std::map<std::string, int> &sampleRows);

    extern template void alignEigenvectors<float>(
        Matrix<float> &, const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &,
        const std::map<std::string, int> &);
    extern template void alignEigenvectors<double>(
        Matrix<double> &, const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &,
        const std::map<std::string, int> &);
}

#endif
