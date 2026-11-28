#ifndef POPULATION_H
#define POPULATION_H

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

namespace Population {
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
    SubpopulationMapping mapSubpopulations(const std::vector<std::string> &familyIds,
                                           const std::vector<std::string> &individualIds,
                                           const std::vector<int> &keep,
                                           const std::vector<std::string> &ids,
                                           const std::vector<std::vector<std::string>> &labelRows);
    void writeFst(const FstInput &input, const std::string &outputPrefix);
}

#endif
