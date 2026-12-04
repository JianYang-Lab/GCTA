#pragma once

#include <Eigen/Dense>

#include <fstream>
#include <map>
#include <string>
#include <vector>

namespace snp_blup {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

struct Input {
    const std::vector<int>& include_;
    const std::vector<int>& keep_;
    const std::vector<double>& mu_;
};

// IDs are FID:IID and rows keep the raw fields that follow them.
// column_count_ is the width of the final split remainder, including the
// empty remainder of a skipped row, while rows holds only remainders with
// at least one field.
struct GeneticValues {
    std::vector<std::string> ids_;
    std::vector<std::vector<std::string>> rows_;
    int column_count_ = 0;
};

GeneticValues read_genetic_values(std::ifstream& input);

template <typename Scalar>
Matrix<Scalar> hard_calls(const Input& input,
                          const std::vector<std::vector<bool>>& snp1,
                          const std::vector<std::vector<bool>>& snp2,
                          const std::vector<std::string>& first_alleles,
                          const std::vector<std::string>& reference_alleles,
                          const Matrix<Scalar>& genetic_values);

template <typename Scalar>
Matrix<Scalar> dosage(const Input& input, std::vector<std::vector<float>>& geno_dose,
                      const Matrix<Scalar>& genetic_values);

// destination is neither resized nor initialized. Only cells whose FID:IID
// is in sample_rows are assigned, so unmatched cells keep whatever the
// caller left there. Records are visited in file order: unknown IDs are
// skipped, a later duplicate overwrites an earlier one, and every even
// field below column_count is converted with atof.
template <typename Scalar>
void align_genetic_values(Matrix<Scalar>& destination,
                          const std::vector<std::string>& ids,
                          const std::vector<std::vector<std::string>>& rows,
                          const std::map<std::string, int>& sample_rows,
                          int column_count);

template <typename Scalar>
void write(const Matrix<Scalar>& effects, const std::vector<int>& include,
           const std::vector<std::string>& snp_names,
           const std::vector<std::string>& reference_alleles,
           const std::string& output_prefix);

extern template Matrix<float> hard_calls<float>(const Input&,
                                                const std::vector<std::vector<bool>>&, const std::vector<std::vector<bool>>&,
                                                const std::vector<std::string>&, const std::vector<std::string>&, const Matrix<float>&);
extern template Matrix<double> hard_calls<double>(const Input&,
                                                  const std::vector<std::vector<bool>>&, const std::vector<std::vector<bool>>&,
                                                  const std::vector<std::string>&, const std::vector<std::string>&, const Matrix<double>&);
extern template Matrix<float> dosage<float>(const Input&, std::vector<std::vector<float>>&,
                                            const Matrix<float>&);
extern template Matrix<double> dosage<double>(const Input&, std::vector<std::vector<float>>&,
                                              const Matrix<double>&);
extern template void align_genetic_values<float>(
    Matrix<float>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&, int);
extern template void align_genetic_values<double>(
    Matrix<double>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&, int);
extern template void write<float>(const Matrix<float>&, const std::vector<int>&,
                                  const std::vector<std::string>&, const std::vector<std::string>&, const std::string&);
extern template void write<double>(const Matrix<double>&, const std::vector<int>&,
                                   const std::vector<std::string>&, const std::vector<std::string>&, const std::string&);
} // namespace snp_blup
