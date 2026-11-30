#ifndef POPULATION_H
#define POPULATION_H

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

namespace Population {
    template<typename Scalar>
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    struct MuInput {
        const std::vector<int> &keep;
        const std::vector<int> &include;
        const std::vector<int> &sex;
        const std::vector<int> &chromosomes;
        int autosomeCount;
        bool dosage;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        const std::vector<std::vector<float>> &genoDose;
        const std::vector<std::string> &secondAlleles;
        const std::vector<std::string> &referenceAlleles;
        int snpCount;
    };

    struct MuResult {
        std::vector<double> mu;
        bool missingSexOnX = false;
    };

    MuResult calculateMu(const MuInput &input);

    struct PaaInput {
        const std::vector<int> &include;
        const std::vector<int> &keep;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        const std::map<std::string, int> &snpNameMap;
        const std::vector<std::string> &referenceAlleles;
        const std::vector<double> &mu;
        const std::vector<std::string> &familyIds;
        const std::vector<std::string> &individualIds;
    };

    struct IbcInput {
        const std::vector<int> &include;
        const std::vector<int> &keep;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        const std::vector<std::string> &secondAlleles;
        const std::vector<std::string> &referenceAlleles;
        const std::vector<double> &mu;
        const std::vector<std::string> &familyIds;
        const std::vector<std::string> &individualIds;
    };

    struct SubpopulationMapping {
        std::vector<std::string> labels;
        std::vector<std::string> names;
    };

    struct FstInput {
        const std::vector<int> &include;
        const std::vector<int> &keep;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        const std::vector<std::string> &firstAlleles;
        const std::vector<std::string> &referenceAlleles;
        const std::vector<double> &mu;
        const std::vector<int> &chromosomes;
        const std::vector<std::string> &snpNames;
        const std::vector<int> &positions;
        const Eigen::MatrixXd &design;
        const std::vector<std::string> &subpopulationNames;
    };

    void writePaa(const std::string &ancestralAlleleFile, const PaaInput &input,
                  const std::string &outputPrefix);
    void writeIbc(bool allEstimators, const IbcInput &input, const std::string &outputPrefix);
    template<typename Scalar>
    void standardizeSubpopulations(Eigen::MatrixXf &X, Vector<Scalar> &sdSNP,
                                   const Matrix<Scalar> &design,
                                   const std::vector<int> &include,
                                   const std::vector<double> &mu, bool dosage,
                                   bool divideByStd, bool missWithMu);
    void scaleChromosomeX(Eigen::MatrixXf &X, const std::vector<int> &sex,
                          const std::vector<int> &keep, bool missWithMu);
    SubpopulationMapping mapSubpopulations(const std::vector<std::string> &familyIds,
                                           const std::vector<std::string> &individualIds,
                                           const std::vector<int> &keep,
                                           const std::vector<std::string> &ids,
                                           const std::vector<std::vector<std::string>> &labelRows);
    void writeFst(const FstInput &input, const std::string &outputPrefix);

    extern template void standardizeSubpopulations<float>(
        Eigen::MatrixXf &, Vector<float> &, const Matrix<float> &,
        const std::vector<int> &, const std::vector<double> &, bool, bool, bool);
    extern template void standardizeSubpopulations<double>(
        Eigen::MatrixXf &, Vector<double> &, const Matrix<double> &,
        const std::vector<int> &, const std::vector<double> &, bool, bool, bool);
}

#endif
