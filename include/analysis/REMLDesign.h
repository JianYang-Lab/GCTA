#ifndef REML_DESIGN_H
#define REML_DESIGN_H

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

namespace REMLDesign {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    // Columns follow the sorted distinct labels, so column 0 is the reference
    // level that the fixed-effect design leaves out. Stable sorting keeps
    // repeated labels in input order before deduplication.
    template<typename Scalar>
    Matrix<Scalar> coefficientMatrix(const std::vector<std::string> &labels,
                                     const std::string &tooManyClasses,
                                     const std::string &singleClass);

    template<typename Scalar>
    struct Design {
        Matrix<Scalar> matrix;
        int columnCount = 0;
    };

    // Fixed effects are ordered intercept, quantitative covariates, discrete
    // dummy columns, quantitative environment, then environment dummy columns.
    // Every discrete and environment factor drops its first sorted level; the
    // quantitative environment matrix is copied whole.
    //
    // A sample without a quantitative covariate record leaves its row of that
    // column uninitialized, exactly as the legacy design did; callers must
    // cover every row before reading the design. A missing discrete covariate
    // record instead keeps the default empty-string level, which then sorts
    // first and becomes the omitted reference level.
    template<typename Scalar>
    Design<Scalar> constructDesign(
        int sampleCount,
        const std::map<std::string, int> &idMap,
        bool hasQuantitativeCovariates, int quantitativeCovariateCount,
        const std::vector<std::string> &quantitativeCovariateIDs,
        const std::vector<std::vector<std::string>> &quantitativeCovariates,
        bool hasDiscreteCovariates, int discreteCovariateCount,
        const std::vector<std::string> &discreteCovariateIDs,
        const std::vector<std::vector<std::string>> &discreteCovariates,
        const std::vector<Matrix<Scalar>> &environmentFactors,
        const Matrix<Scalar> &quantitativeEnvironment);

    extern template Matrix<float> coefficientMatrix<float>(
        const std::vector<std::string> &, const std::string &, const std::string &);
    extern template Matrix<double> coefficientMatrix<double>(
        const std::vector<std::string> &, const std::string &, const std::string &);

    extern template Design<float> constructDesign<float>(
        int, const std::map<std::string, int> &, bool, int,
        const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, bool, int,
        const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &,
        const std::vector<Matrix<float>> &, const Matrix<float> &);
    extern template Design<double> constructDesign<double>(
        int, const std::map<std::string, int> &, bool, int,
        const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, bool, int,
        const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &,
        const std::vector<Matrix<double>> &, const Matrix<double> &);
}

#endif
