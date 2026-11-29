#ifndef HE_REGRESSION_H
#define HE_REGRESSION_H

#include <Eigen/Dense>

#include <fstream>
#include <functional>
#include <string>
#include <vector>

namespace HERegression {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    using Reader = std::function<float()>;
    using Finalize = std::function<void()>;

    struct GrmInputs {
        int individuals;
        std::vector<std::ifstream *> streams;
    };

    GrmInputs openGrmInputs(const std::vector<std::string> &prefixes,
                            std::vector<std::string> &ids,
                            const std::function<int(const std::string &, std::vector<std::string> &)> &readIds);

    template<typename Scalar>
    struct Input {
        const Vector<Scalar> &phenotype;
        const std::vector<int> &grmKeep;
        int grmIndividuals;
        const std::vector<Reader> &readers;
        const Finalize &closeInputs;
        const std::string &outputPrefix;
    };

    template<typename Scalar>
    void run(const Input<Scalar> &input);

    extern template void run<float>(const Input<float> &);
    extern template void run<double>(const Input<double> &);
}

#endif
