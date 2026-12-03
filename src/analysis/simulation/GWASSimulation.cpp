#include "analysis/simulation/GWASSimulation.h"

#include "analysis/stat/StatLib.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <vector>

GWASSimulation::QtlFile GWASSimulation::readQtlFile(
    const std::string& filename, const std::map<std::string, int>& snpNameMap) {
    QtlFile qtl;

    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    std::string name, remainder;
    double effect = 0.0;
    LOGGER << "Reading a list of SNPs (as causal variants) from [" + filename + "]." << std::endl;
    std::map<std::string, int>::const_iterator iter, end = snpNameMap.end();
    std::vector<std::string> fields;
    while (input) {
        input >> name;
        if (input.eof()) break;
        iter = snpNameMap.find(name);
        if (std::getline(input, remainder) && split_legacy_string(remainder, fields, " \t\n") > 0) {
            qtl.haveEffects.push_back(1);
            effect = atof(fields[0].c_str());
            if (std::fabs(effect) > 1e5) {
                LOGGER.e(0, "invalid effect size specified for the causal variant [" + remainder + "].");
            }
        } else {
            qtl.haveEffects.push_back(0);
            effect = 0.0;
        }
        if (iter != end) {
            qtl.names.push_back(name);
            qtl.positions.push_back(iter->second);
            qtl.effects.push_back(effect);
        }
    }
    std::vector<std::string> names = qtl.names;
    std::stable_sort(names.begin(), names.end());
    names.erase(std::unique(names.begin(), names.end()), names.end());
    input.close();

    if (names.size() < qtl.names.size()) LOGGER.e(0, "there are duplicated SNP IDs.");
    LOGGER << qtl.positions.size() << " SNPs (as causal variants) to be included from [" + filename + "]." << std::endl;
    return qtl;
}

void GWASSimulation::writeParameters(const std::vector<std::string>& qtlNames,
                                     const std::vector<int>& qtlPositions,
                                     const std::vector<double>& qtlEffects,
                                     const std::vector<std::string>& referenceAlleles,
                                     const std::vector<double>& mu, const std::string& outputPrefix) {
    const std::string filename = outputPrefix + ".par";
    std::ofstream output(filename.c_str());
    if (!output) LOGGER.e(0, "cannot open par file [" + filename + "] to write!");
    output << "QTL\tRefAllele\tFrequency\tEffect" << std::endl;
    for (int i = 0; i < static_cast<int>(qtlEffects.size()); i++) {
        output << qtlNames[i] << "\t" << referenceAlleles[qtlPositions[i]] << "\t"
               << 0.5 * mu[qtlPositions[i]] << "\t" << qtlEffects[i] << std::endl;
    }
    output.close();
    LOGGER << "Simulated QTL effect(s) have been saved in [" + filename + "]." << std::endl;
}

void GWASSimulation::writePhenotypes(const std::vector<std::vector<double>>& values,
                                     const std::vector<int>& keep,
                                     const std::vector<std::string>& familyIds,
                                     const std::vector<std::string>& individualIds,
                                     const std::string& outputPrefix) {
    const std::string filename = outputPrefix + ".phen";
    std::ofstream output(filename.c_str());
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    for (int i = 0; i < static_cast<int>(keep.size()); i++) {
        output << familyIds[keep[i]] << " " << individualIds[keep[i]] << " ";
        for (const std::vector<double>& column : values) output << column[i] << " ";
        output << std::endl;
    }
    output.close();
}

void GWASSimulation::run(const Input& input) {
    const bool caseControl = input.caseCount > 0 || input.controlCount > 0;
    double geneticVariance = 0.0;
    double environmentalVariance = 1.0;
    std::vector<double> genetic(input.keep.size());
    if (input.heritability > 0.0) {
        for (int i = 0; i < static_cast<int>(input.keep.size()); i++) {
            for (int j = 0; j < static_cast<int>(input.qtlEffects.size()); j++) {
                genetic[i] += input.genotypes(i, j) * input.qtlEffects[j];
            }
        }
        geneticVariance = StatLib::var(genetic);
        environmentalVariance = geneticVariance * (1.0 / input.heritability - 1.0);
    }
    const double environmentalSd = std::sqrt(environmentalVariance);

    writeParameters(input.qtlNames, input.qtlPositions, input.qtlEffects,
                    input.referenceAlleles, input.mu, input.outputPrefix);

    LOGGER << "Simulating GWAS based on the real genotyped data with " << input.replicates << " replicate(s) ..." << std::endl;
    std::vector<std::vector<double>> values(input.replicates);
    int caseBuffer = 0;
    int controlBuffer = 0;
    for (int i = 0; i < input.replicates; i++) {
        values[i].resize(input.keep.size());
        for (int j = 0; j < static_cast<int>(input.keep.size()); j++) {
            if (input.heritability < 1.0) values[i][j] = genetic[j] + environmentalSd * input.normal();
            else values[i][j] = genetic[j];
        }
        if (caseControl) {
            caseBuffer = 0;
            controlBuffer = 0;
            std::vector<double> sorted(values[i]);
            std::stable_sort(sorted.begin(), sorted.end());
            const auto numControls = static_cast<int>(input.totalIndividuals * (1.0 - input.prevalence));
            const double threshold = 0.5 * (sorted[numControls] + sorted[numControls - 1]);
            for (int j = 0; j < static_cast<int>(input.keep.size()); j++) {
                if (values[i][j] > threshold) {
                    if (caseBuffer < input.caseCount) {
                        values[i][j] = 2;
                        caseBuffer++;
                    } else {
                        values[i][j] = -9;
                    }
                } else {
                    if (controlBuffer < input.controlCount) {
                        values[i][j] = 1;
                        controlBuffer++;
                    } else {
                        values[i][j] = -9;
                    }
                }
            }
        }
    }

    if (!input.emBayesB) {
        writePhenotypes(values, input.keep, input.familyIds, input.individualIds, input.outputPrefix);
        if (caseControl) {
            LOGGER << "Simulated " << caseBuffer << " cases and " << input.controlCount
                   << " controls have been saved in [" + input.outputPrefix + ".phen" + "]." << std::endl;
        } else {
            LOGGER << "Simulated phenotypes of " << input.keep.size()
                   << " individuals have been saved in [" + input.outputPrefix + ".phen" + "]." << std::endl;
        }
        return;
    }

    const std::string filename = input.outputPrefix + ".emb";
    std::ofstream output(filename.c_str());
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    LOGGER << "Saving the simulated data to the file [" + filename + "] (in emBayesB format)." << std::endl;
    for (int i = 0; i < static_cast<int>(input.keep.size()); i++) {
        if (values[0][i] == -9) continue;
        output << input.individualIds[input.keep[i]] << " " << genetic[i] << " " << values[0][i] << std::endl;
        for (int j = 0; j < static_cast<int>(input.include.size()); j++) {
            if (input.snp1[input.include[j]][input.keep[i]] && !input.snp2[input.include[j]][input.keep[i]]) {
                output << input.mu[input.include[j]] << " ";
            } else {
                output << static_cast<double>(input.snp1[input.include[j]][input.keep[i]] +
                                              input.snp2[input.include[j]][input.keep[i]])
                       << " ";
            }
        }
        output << std::endl;
    }
    output.close();
    LOGGER << "Simulated data (" << input.keep.size() << " individuals and " << input.include.size()
           << " SNPs) has been saved in [" + filename + "]." << std::endl;
}
