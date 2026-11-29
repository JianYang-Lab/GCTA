#ifndef MLMA_H
#define MLMA_H

#include <Eigen/Dense>

#include <functional>
#include <iosfwd>
#include <map>
#include <string>
#include <vector>

namespace MLMA {
    struct AssociationRecord {
        int chr;
        std::string SNP;
        int bp;
        std::string A1;
        std::string A2;
        double freq;
        double b;
        double se;
        double p;
    };

    void writeAssociationHeader(std::ostream &out);
    void writeAssociationRow(std::ostream &out, const AssociationRecord &record);

    struct LocoChromosomes {
        std::vector<int> unique;
        std::vector<int> autosomes;
    };

    LocoChromosomes locoChromosomes(const std::vector<int> &markerChromosomes, int autosomeNum);

    struct SampleMap {
        std::vector<std::string> ids;
        std::map<std::string, int> indices;
    };

    SampleMap sampleMap(const std::vector<std::string> &familyIds,
        const std::vector<std::string> &individualIds, const std::vector<int> &keep);

    struct VarianceNames {
        std::vector<std::string> variance;
        std::vector<std::string> heritability;
    };

    VarianceNames varianceNames(int grmCount);

    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    template<typename Scalar>
    Vector<Scalar> phenotype(const std::vector<std::string> &phenotypeIds,
        const std::vector<std::vector<std::string>> &values, int mphen,
        const std::map<std::string, int> &sampleIndices, int sampleCount);

    template<typename Scalar>
    std::vector<float> associationPhenotype(const Vector<Scalar> &y, const Matrix<Scalar> &X,
        const Vector<Scalar> &coefficients, bool noAdjCovar);

    template<typename Scalar>
    struct AlignedGrm {
        Matrix<Scalar> values;
        Eigen::MatrixXf counts;
    };
    using BlockReader = std::function<Eigen::MatrixXf(int, int)>;
    using Inverse = std::function<bool(int, float *)>;

    bool invertFlatLU(int n, float *matrix, double &logdet);

    template<typename Scalar>
    Matrix<Scalar> makeLocoGrm(unsigned long targetChromosome, const std::vector<int> &chrs,
        const std::vector<float *> &grmChrs, const std::vector<float> &markerCount,
        const std::vector<int> &kp, unsigned long n);

    template<typename Scalar>
    Matrix<Scalar> copyGrm(const Matrix<Scalar> &source, const std::vector<int> &kp);

    template<typename Scalar>
    Matrix<Scalar> copyFlatGrm(const float *source, unsigned long n, const std::vector<int> &kp);

    template<typename Scalar>
    Matrix<Scalar> alignGrm(const Matrix<Scalar> &source, const std::vector<int> &kp);

    template<typename Scalar>
    AlignedGrm<Scalar> alignGrm(const Matrix<Scalar> &source, const Eigen::MatrixXf &sourceN,
        const std::vector<int> &kp);

    template<typename Scalar>
    void subtractGrm(Matrix<Scalar> &base, const Eigen::MatrixXf &baseN,
        const Matrix<Scalar> &subtract, const Eigen::MatrixXf &subtractN, const std::vector<int> &kp);

    template<typename Scalar>
    struct Input {
        const float *phenotype;
        Matrix<Scalar> &inverseVariance;
        int sampleCount;
        int markerCount;
        const BlockReader &readBlock;
    };

    template<typename Scalar>
    struct CovariateInput {
        const float *phenotype;
        Matrix<Scalar> &inverseVariance;
        Matrix<Scalar> &fixedEffects;
        int covariateCount;
        int sampleCount;
        int markerCount;
        const BlockReader &readBlock;
        const Inverse &invert;
    };

    template<typename Scalar>
    struct Result {
        Vector<Scalar> beta;
        Vector<Scalar> se;
        Vector<Scalar> pval;
    };

    template<typename Scalar>
    Result<Scalar> run(const Input<Scalar> &input);
    template<typename Scalar>
    Result<Scalar> runWithCovariates(const CovariateInput<Scalar> &input);

    extern template Vector<float> phenotype<float>(const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, int, const std::map<std::string, int> &, int);
    extern template Vector<double> phenotype<double>(const std::vector<std::string> &,
        const std::vector<std::vector<std::string>> &, int, const std::map<std::string, int> &, int);
    extern template std::vector<float> associationPhenotype<float>(const Vector<float> &,
        const Matrix<float> &, const Vector<float> &, bool);
    extern template std::vector<float> associationPhenotype<double>(const Vector<double> &,
        const Matrix<double> &, const Vector<double> &, bool);
    extern template Matrix<float> makeLocoGrm<float>(unsigned long, const std::vector<int> &,
        const std::vector<float *> &, const std::vector<float> &, const std::vector<int> &, unsigned long);
    extern template Matrix<double> makeLocoGrm<double>(unsigned long, const std::vector<int> &,
        const std::vector<float *> &, const std::vector<float> &, const std::vector<int> &, unsigned long);
    extern template Matrix<float> copyGrm<float>(const Matrix<float> &, const std::vector<int> &);
    extern template Matrix<double> copyGrm<double>(const Matrix<double> &, const std::vector<int> &);
    extern template Matrix<float> copyFlatGrm<float>(const float *, unsigned long, const std::vector<int> &);
    extern template Matrix<double> copyFlatGrm<double>(const float *, unsigned long, const std::vector<int> &);
    extern template Matrix<float> alignGrm<float>(const Matrix<float> &, const std::vector<int> &);
    extern template Matrix<double> alignGrm<double>(const Matrix<double> &, const std::vector<int> &);
    extern template AlignedGrm<float> alignGrm<float>(const Matrix<float> &, const Eigen::MatrixXf &,
        const std::vector<int> &);
    extern template AlignedGrm<double> alignGrm<double>(const Matrix<double> &, const Eigen::MatrixXf &,
        const std::vector<int> &);
    extern template void subtractGrm<float>(Matrix<float> &, const Eigen::MatrixXf &,
        const Matrix<float> &, const Eigen::MatrixXf &, const std::vector<int> &);
    extern template void subtractGrm<double>(Matrix<double> &, const Eigen::MatrixXf &,
        const Matrix<double> &, const Eigen::MatrixXf &, const std::vector<int> &);
    extern template Result<float> run<float>(const Input<float> &);
    extern template Result<double> run<double>(const Input<double> &);
    extern template Result<float> runWithCovariates<float>(const CovariateInput<float> &);
    extern template Result<double> runWithCovariates<double>(const CovariateInput<double> &);
}

#endif
