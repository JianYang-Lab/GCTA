#pragma once

#include <Eigen/Dense>

#include <fstream>
#include <map>
#include <string>
#include <vector>

namespace pca_loading {
struct Input {
    const std::vector<int>& include_;
    const std::vector<int>& keep_;
    const std::vector<std::vector<bool>>& snp1_;
    const std::vector<std::vector<bool>>& snp2_;
    const std::vector<std::string>& first_alleles_;
    const std::vector<std::string>& reference_alleles_;
    const std::vector<std::string>& other_alleles_;
    const std::vector<std::string>& snp_names_;
    const std::vector<double>& mu_;
    const Eigen::MatrixXd& eigenvectors_;
    const std::vector<double>& eigenvalues_;
};

void write(const Input& input, const std::string& output_prefix);

// Reads at most expected_count values from the already opened eigenvalue
// stream and returns them. An unreadable value leaves the previous value in
// the reused buffer, as the legacy loop did, while a token parsed as zero is
// reported as an invalid eigenvalue.
std::vector<double> read_eigenvalues(std::ifstream& input, int expected_count,
                                     const std::string& eigenval_file,
                                     const std::string& eigenvec_file);

template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

// destination is neither resized nor initialized. Only columns whose
// FID:IID is in sample_rows are assigned, in keep row order, so unmatched
// cells keep whatever the caller left there. Records are visited in file
// order: unknown IDs are skipped, a later duplicate overwrites an earlier
// one, and values are converted with atof.
template <typename Scalar>
void align_eigenvectors(Matrix<Scalar>& destination,
                        const std::vector<std::string>& ids,
                        const std::vector<std::vector<std::string>>& rows,
                        const std::map<std::string, int>& sample_rows);

extern template void align_eigenvectors<float>(
    Matrix<float>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&);
extern template void align_eigenvectors<double>(
    Matrix<double>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&);
} // namespace pca_loading
