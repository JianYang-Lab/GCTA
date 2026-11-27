#ifndef LD_SCORE_H
#define LD_SCORE_H

#include <Eigen/Dense>

#include <functional>
#include <string>
#include <vector>

namespace LDScore {
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    using MatrixReader = std::function<Eigen::MatrixXf(std::vector<int> &, bool)>;

    struct Input {
        const std::vector<int> &include;
        const std::vector<int> &chromosomes;
        const std::vector<int> &positions;
        int sampleCount;
        bool adjust;
        const MatrixReader &readMatrix;
    };

    struct Partitions {
        std::vector<int> primary;
        std::vector<int> secondary;
        std::vector<int> limits;
    };

    Partitions partition(const Input &input, int windowBp, int windowSnp = 0);

    template<typename Scalar>
    void accumulate(const Input &input, const std::vector<int> &points,
                    const std::vector<int> &limits, Vector<Scalar> &meanRsq,
                    Vector<Scalar> &snpNum, Vector<Scalar> &maxRsq, bool second,
                    double rsqCutoff, bool dominance);

    template<typename Scalar>
    void write(const Input &input, int windowSize, double rsqCutoff, bool dominance,
               const std::vector<std::string> &snpNames, const std::vector<double> &mu,
               const std::string &outputPrefix);

    extern template void accumulate<float>(const Input &, const std::vector<int> &,
        const std::vector<int> &, Vector<float> &, Vector<float> &, Vector<float> &, bool, double, bool);
    extern template void accumulate<double>(const Input &, const std::vector<int> &,
        const std::vector<int> &, Vector<double> &, Vector<double> &, Vector<double> &, bool, double, bool);
    extern template void write<float>(const Input &, int, double, bool,
        const std::vector<std::string> &, const std::vector<double> &, const std::string &);
    extern template void write<double>(const Input &, int, double, bool,
        const std::vector<std::string> &, const std::vector<double> &, const std::string &);
}

#endif
