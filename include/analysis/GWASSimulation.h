#ifndef GWAS_SIMULATION_H
#define GWAS_SIMULATION_H

#include <Eigen/Dense>

#include <functional>
#include <string>
#include <vector>

namespace GWASSimulation {
    using NormalGenerator = std::function<double()>;

    struct Input {
        int replicates;
        int caseCount;
        int controlCount;
        int totalIndividuals;
        double heritability;
        double prevalence;
        bool emBayesB;
        const std::vector<std::string> &qtlNames;
        const std::vector<int> &qtlPositions;
        const std::vector<double> &qtlEffects;
        const Eigen::MatrixXf &genotypes;
        const std::vector<int> &keep;
        const std::vector<int> &include;
        const std::vector<std::string> &referenceAlleles;
        const std::vector<std::string> &familyIds;
        const std::vector<std::string> &individualIds;
        const std::vector<double> &mu;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        const NormalGenerator &normal;
        const std::string &outputPrefix;
    };

    void writeParameters(const std::vector<std::string> &qtlNames,
                         const std::vector<int> &qtlPositions,
                         const std::vector<double> &qtlEffects,
                         const std::vector<std::string> &referenceAlleles,
                         const std::vector<double> &mu, const std::string &outputPrefix);
    void writePhenotypes(const std::vector<std::vector<double>> &values,
                         const std::vector<int> &keep,
                         const std::vector<std::string> &familyIds,
                         const std::vector<std::string> &individualIds,
                         const std::string &outputPrefix);
    void run(const Input &input);
}

#endif
