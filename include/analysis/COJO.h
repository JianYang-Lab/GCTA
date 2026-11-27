#ifndef COJO_H
#define COJO_H

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <functional>
#include <vector>

namespace COJO {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    template<typename Scalar>
    using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
    using Initialize = std::function<bool(const std::vector<int> &)>;

    template<typename Scalar>
    struct Input {
        const Vector<Scalar> &beta;
        const Vector<Scalar> &betaSe;
        const Vector<Scalar> &D_N;
        const Vector<Scalar> &Nd;
        const Vector<Scalar> &MSX;
        const Vector<Scalar> &MSX_B;
        const Sparse<Scalar> &B_N;
        const Sparse<Scalar> &B_N_i;
        const Sparse<Scalar> &B_i;
        const Sparse<Scalar> &Z_N;
        const Sparse<Scalar> &Z;
        double &residualVariance;
        double phenotypicVariance;
        double collinear;
        double gc;
        bool actualGenotypes;
        const Initialize &initializeB;
        const Initialize &initializeZ;
    };

    template<typename Scalar>
    Matrix<Scalar> ldCorrelation(const Sparse<Scalar> &B, const Vector<Scalar> &MSX_B,
                                 const std::vector<int> &indices);

    template<typename Scalar>
    double residualVariance(const Input<Scalar> &input, const std::vector<int> &selected,
                            const Vector<Scalar> &jointEffects, const Vector<Scalar> &marginalEffects);

    template<typename Scalar>
    void joint(const Input<Scalar> &input, const std::vector<int> &indices,
               Vector<Scalar> &effects, Vector<Scalar> &standardErrors, Vector<Scalar> &pvalues);

    template<typename Scalar>
    void conditional(const Input<Scalar> &input, const std::vector<int> &selected,
                     const std::vector<int> &remaining, Vector<Scalar> &effects,
                     Vector<Scalar> &standardErrors, Vector<Scalar> &pvalues);

    extern template Matrix<float> ldCorrelation<float>(const Sparse<float> &, const Vector<float> &,
        const std::vector<int> &);
    extern template Matrix<double> ldCorrelation<double>(const Sparse<double> &, const Vector<double> &,
        const std::vector<int> &);
    extern template double residualVariance<float>(const Input<float> &, const std::vector<int> &,
        const Vector<float> &, const Vector<float> &);
    extern template double residualVariance<double>(const Input<double> &, const std::vector<int> &,
        const Vector<double> &, const Vector<double> &);
    extern template void joint<float>(const Input<float> &, const std::vector<int> &,
        Vector<float> &, Vector<float> &, Vector<float> &);
    extern template void joint<double>(const Input<double> &, const std::vector<int> &,
        Vector<double> &, Vector<double> &, Vector<double> &);
    extern template void conditional<float>(const Input<float> &, const std::vector<int> &,
        const std::vector<int> &, Vector<float> &, Vector<float> &, Vector<float> &);
    extern template void conditional<double>(const Input<double> &, const std::vector<int> &,
        const std::vector<int> &, Vector<double> &, Vector<double> &, Vector<double> &);
}

#endif
