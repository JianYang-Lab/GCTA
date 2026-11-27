#ifndef COJO_H
#define COJO_H

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <cstdint>
#include <functional>
#include <iosfwd>
#include <string>
#include <vector>

namespace COJO {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    template<typename Scalar>
    using Sparse = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, long long>;
    using Initialize = std::function<bool(const std::vector<int> &)>;

    void partitionGiven(const std::vector<std::string> &requestedSnps,
                        const std::vector<std::string> &snpNames, const std::vector<int> &include,
                        std::vector<int> &given, std::vector<int> &remaining);

    struct GivenRecord {
        int chr;
        std::string snp;
        int bp;
        std::string refA;
        double freq;
        double b;
        double se;
        double p;
    };

    void writeGiven(std::ostream &out, const std::vector<GivenRecord> &records);

    struct ConditionalRecord {
        int chr;
        std::string snp;
        int bp;
        std::string refA;
        double freq;
        double b;
        double se;
        double p;
        double n;
        double freqGeno;
        double bC;
        double bCSe;
        double pC;
    };

    void writeConditional(std::ostream &out, const std::vector<ConditionalRecord> &records,
                          bool gcAdjusted, double pThreshold);

    struct JointRecord {
        int chr;
        std::string snp;
        int bp;
        std::string refA;
        double freq;
        double b;
        double se;
        double p;
        double n;
        double freqGeno;
        double bJ;
        double bJSe;
        double pJ;
        double nextLd;
    };

    void writeJoint(std::ostream &out, const std::vector<JointRecord> &records, bool gcAdjusted);

    template<typename Scalar>
    void summaryMoments(const Vector<Scalar> &frequency, const Vector<Scalar> &beta,
                        const Vector<Scalar> &betaSe, const Vector<Scalar> &originalN,
                        const Vector<Scalar> &genotypeVariance, double phenotypicVariance,
                        bool actualGenotypes, Vector<Scalar> &MSX, Vector<Scalar> &Nd);

    template<typename Scalar>
    void writeLd(std::ostream &out, const std::vector<std::string> &names,
                 const Matrix<Scalar> &correlation);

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
    using GenotypeReader = std::function<Vector<Scalar>(int)>;

    template<typename Scalar>
    struct SparseInput {
        const Vector<Scalar> &Nd;
        const Vector<Scalar> &MSX;
        const Vector<Scalar> &MSX_B;
        const std::vector<int> &include;
        const std::vector<int> &chromosomes;
        const std::vector<int> &positions;
        int sampleCount;
        int windowSize;
        bool actualGenotypes;
        double collinear;
        const GenotypeReader<Scalar> &readGenotype;
    };

    template<typename Scalar>
    bool initializeB(const SparseInput<Scalar> &input, const std::vector<int> &indices,
                     Sparse<Scalar> &B, Sparse<Scalar> &B_N, Sparse<Scalar> &B_i,
                     Sparse<Scalar> &B_N_i, Vector<Scalar> &D_N);

    template<typename Scalar>
    void initializeZ(const SparseInput<Scalar> &input, const std::vector<int> &indices,
                     Sparse<Scalar> &Z, Sparse<Scalar> &Z_N);

    template<typename Scalar>
    struct SparseInsertionState {
        Sparse<Scalar> &B;
        Sparse<Scalar> &B_N;
        Sparse<Scalar> &B_i;
        Sparse<Scalar> &B_N_i;
        Vector<Scalar> &D_N;
        Sparse<Scalar> &Z;
        Sparse<Scalar> &Z_N;
        int &collinearRemovals;
    };

    template<typename Scalar>
    bool insertBAndZ(const SparseInput<Scalar> &input, const std::vector<int> &indices,
                     int insertIndex, SparseInsertionState<Scalar> &state);

    template<typename Scalar>
    struct SparseErasureState {
        Sparse<Scalar> &B;
        Sparse<Scalar> &B_N;
        Sparse<Scalar> &B_i;
        Sparse<Scalar> &B_N_i;
        Vector<Scalar> &D_N;
        Sparse<Scalar> &Z;
        Sparse<Scalar> &Z_N;
    };

    template<typename Scalar>
    void eraseBAndZ(const SparseInput<Scalar> &input, const std::vector<int> &selectedIndices,
                    int eraseIndex, SparseErasureState<Scalar> &state);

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

    template<typename Scalar>
    using EntryConditional = std::function<void(const std::vector<int> &, const std::vector<int> &,
        Vector<Scalar> &, Vector<Scalar> &, Vector<Scalar> &)>;

    template<typename Scalar>
    using EntryInsert = std::function<bool(const std::vector<int> &, int)>;

    template<typename Scalar>
    struct EntryState {
        std::vector<int> &selected;
        std::vector<int> &remaining;
        Vector<Scalar> &effects;
        Vector<Scalar> &standardErrors;
        Vector<Scalar> &pvalues;
        const EntryConditional<Scalar> &conditionalCallback;
        const EntryInsert<Scalar> &insertCallback;
    };

    template<typename Scalar>
    bool selectEntry(const EntryState<Scalar> &state, double pCutoff);

    template<typename Scalar>
    using BackwardJoint = std::function<void(const std::vector<int> &, Vector<Scalar> &,
        Vector<Scalar> &, Vector<Scalar> &)>;

    template<typename Scalar>
    using BackwardErase = std::function<void(const std::vector<int> &, int)>;

    template<typename Scalar>
    struct BackwardState {
        std::vector<int> &selected;
        Vector<Scalar> &effects;
        Vector<Scalar> &standardErrors;
        Vector<Scalar> &pvalues;
        int &removals;
        const BackwardJoint<Scalar> &jointCallback;
        const BackwardErase<Scalar> &eraseCallback;
    };

    template<typename Scalar>
    void selectBackward(const BackwardState<Scalar> &state, double pCutoff);

    template<typename Scalar>
    using StepwiseEntry = std::function<bool(std::vector<int> &, std::vector<int> &,
        Vector<Scalar> &, Vector<Scalar> &, Vector<Scalar> &)>;

    template<typename Scalar>
    using StepwiseBackward = std::function<void(std::vector<int> &, Vector<Scalar> &,
        Vector<Scalar> &, Vector<Scalar> &)>;

    template<typename Scalar>
    struct StepwiseState {
        std::vector<int> &selected;
        std::vector<int> &remaining;
        Vector<Scalar> &effects;
        Vector<Scalar> &standardErrors;
        Vector<Scalar> &pvalues;
        const Vector<Scalar> &marginalChisq;
        const Vector<Scalar> &marginalPvalues;
        int includeCount;
        double pCutoff;
        int algorithm;
        uint64_t topSNPs;
        const StepwiseEntry<Scalar> &entryCallback;
        const StepwiseBackward<Scalar> &backwardCallback;
    };

    template<typename Scalar>
    void selectStepwise(const StepwiseState<Scalar> &state);

    extern template void summaryMoments<float>(const Vector<float> &, const Vector<float> &,
        const Vector<float> &, const Vector<float> &, const Vector<float> &, double, bool,
        Vector<float> &, Vector<float> &);
    extern template void summaryMoments<double>(const Vector<double> &, const Vector<double> &,
        const Vector<double> &, const Vector<double> &, const Vector<double> &, double, bool,
        Vector<double> &, Vector<double> &);
    extern template bool initializeB<float>(const SparseInput<float> &, const std::vector<int> &,
        Sparse<float> &, Sparse<float> &, Sparse<float> &, Sparse<float> &, Vector<float> &);
    extern template bool initializeB<double>(const SparseInput<double> &, const std::vector<int> &,
        Sparse<double> &, Sparse<double> &, Sparse<double> &, Sparse<double> &, Vector<double> &);
    extern template void initializeZ<float>(const SparseInput<float> &, const std::vector<int> &,
        Sparse<float> &, Sparse<float> &);
    extern template void initializeZ<double>(const SparseInput<double> &, const std::vector<int> &,
        Sparse<double> &, Sparse<double> &);
    extern template bool insertBAndZ<float>(const SparseInput<float> &, const std::vector<int> &,
        int, SparseInsertionState<float> &);
    extern template bool insertBAndZ<double>(const SparseInput<double> &, const std::vector<int> &,
        int, SparseInsertionState<double> &);
    extern template void eraseBAndZ<float>(const SparseInput<float> &, const std::vector<int> &,
        int, SparseErasureState<float> &);
    extern template void eraseBAndZ<double>(const SparseInput<double> &, const std::vector<int> &,
        int, SparseErasureState<double> &);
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
    extern template bool selectEntry<float>(const EntryState<float> &, double);
    extern template bool selectEntry<double>(const EntryState<double> &, double);
    extern template void selectBackward<float>(const BackwardState<float> &, double);
    extern template void selectBackward<double>(const BackwardState<double> &, double);
    extern template void selectStepwise<float>(const StepwiseState<float> &);
    extern template void selectStepwise<double>(const StepwiseState<double> &);
    extern template void writeLd<float>(std::ostream &, const std::vector<std::string> &,
        const Matrix<float> &);
    extern template void writeLd<double>(std::ostream &, const std::vector<std::string> &,
        const Matrix<double> &);
}

#endif
