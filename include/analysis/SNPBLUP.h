#ifndef SNP_BLUP_H
#define SNP_BLUP_H

#include <Eigen/Dense>

#include <string>
#include <vector>

namespace SNPBLUP {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    struct Input {
        const std::vector<int> &include;
        const std::vector<int> &keep;
        const std::vector<double> &mu;
    };

    template<typename Scalar>
    Matrix<Scalar> hardCalls(const Input &input,
        const std::vector<std::vector<bool>> &snp1,
        const std::vector<std::vector<bool>> &snp2,
        const std::vector<std::string> &firstAlleles,
        const std::vector<std::string> &referenceAlleles,
        const Matrix<Scalar> &geneticValues);

    template<typename Scalar>
    Matrix<Scalar> dosage(const Input &input, std::vector<std::vector<float>> &genoDose,
                          const Matrix<Scalar> &geneticValues);

    template<typename Scalar>
    void write(const Matrix<Scalar> &effects, const std::vector<int> &include,
               const std::vector<std::string> &snpNames,
               const std::vector<std::string> &referenceAlleles,
               const std::string &outputPrefix);

    extern template Matrix<float> hardCalls<float>(const Input &,
        const std::vector<std::vector<bool>> &, const std::vector<std::vector<bool>> &,
        const std::vector<std::string> &, const std::vector<std::string> &, const Matrix<float> &);
    extern template Matrix<double> hardCalls<double>(const Input &,
        const std::vector<std::vector<bool>> &, const std::vector<std::vector<bool>> &,
        const std::vector<std::string> &, const std::vector<std::string> &, const Matrix<double> &);
    extern template Matrix<float> dosage<float>(const Input &, std::vector<std::vector<float>> &,
                                                const Matrix<float> &);
    extern template Matrix<double> dosage<double>(const Input &, std::vector<std::vector<float>> &,
                                                  const Matrix<double> &);
    extern template void write<float>(const Matrix<float> &, const std::vector<int> &,
        const std::vector<std::string> &, const std::vector<std::string> &, const std::string &);
    extern template void write<double>(const Matrix<double> &, const std::vector<int> &,
        const std::vector<std::string> &, const std::vector<std::string> &, const std::string &);
}

#endif
