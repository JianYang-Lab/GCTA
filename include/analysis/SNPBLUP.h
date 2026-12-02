#ifndef SNP_BLUP_H
#define SNP_BLUP_H

#include <Eigen/Dense>

#include <fstream>
#include <map>
#include <string>
#include <vector>

namespace SNPBLUP {
template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

struct Input {
    const std::vector<int>& include;
    const std::vector<int>& keep;
    const std::vector<double>& mu;
};

// IDs are FID:IID and rows keep the raw fields that follow them.
// columnCount is the width of the final split remainder, including the
// empty remainder of a skipped row, while rows holds only remainders with
// at least one field.
struct GeneticValues {
    std::vector<std::string> ids;
    std::vector<std::vector<std::string>> rows;
    int columnCount = 0;
};

GeneticValues readGeneticValues(std::ifstream& input);

template <typename Scalar>
Matrix<Scalar> hardCalls(const Input& input,
                         const std::vector<std::vector<bool>>& snp1,
                         const std::vector<std::vector<bool>>& snp2,
                         const std::vector<std::string>& firstAlleles,
                         const std::vector<std::string>& referenceAlleles,
                         const Matrix<Scalar>& geneticValues);

template <typename Scalar>
Matrix<Scalar> dosage(const Input& input, std::vector<std::vector<float>>& genoDose,
                      const Matrix<Scalar>& geneticValues);

// destination is neither resized nor initialized. Only cells whose FID:IID
// is in sampleRows are assigned, so unmatched cells keep whatever the
// caller left there. Records are visited in file order: unknown IDs are
// skipped, a later duplicate overwrites an earlier one, and every even
// field below columnCount is converted with atof.
template <typename Scalar>
void alignGeneticValues(Matrix<Scalar>& destination,
                        const std::vector<std::string>& ids,
                        const std::vector<std::vector<std::string>>& rows,
                        const std::map<std::string, int>& sampleRows,
                        int columnCount);

template <typename Scalar>
void write(const Matrix<Scalar>& effects, const std::vector<int>& include,
           const std::vector<std::string>& snpNames,
           const std::vector<std::string>& referenceAlleles,
           const std::string& outputPrefix);

extern template Matrix<float> hardCalls<float>(const Input&,
                                               const std::vector<std::vector<bool>>&, const std::vector<std::vector<bool>>&,
                                               const std::vector<std::string>&, const std::vector<std::string>&, const Matrix<float>&);
extern template Matrix<double> hardCalls<double>(const Input&,
                                                 const std::vector<std::vector<bool>>&, const std::vector<std::vector<bool>>&,
                                                 const std::vector<std::string>&, const std::vector<std::string>&, const Matrix<double>&);
extern template Matrix<float> dosage<float>(const Input&, std::vector<std::vector<float>>&,
                                            const Matrix<float>&);
extern template Matrix<double> dosage<double>(const Input&, std::vector<std::vector<float>>&,
                                              const Matrix<double>&);
extern template void alignGeneticValues<float>(
    Matrix<float>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&, int);
extern template void alignGeneticValues<double>(
    Matrix<double>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&,
    const std::map<std::string, int>&, int);
extern template void write<float>(const Matrix<float>&, const std::vector<int>&,
                                  const std::vector<std::string>&, const std::vector<std::string>&, const std::string&);
extern template void write<double>(const Matrix<double>&, const std::vector<int>&,
                                   const std::vector<std::string>&, const std::vector<std::string>&, const std::string&);
} // namespace SNPBLUP

#endif
