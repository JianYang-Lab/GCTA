#include "analysis/simulation/GWASSimulation.h"

#include "analysis/stat/StatLib.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <vector>

gwas_simulation::QtlFile gwas_simulation::read_qtl_file(
    const std::string& filename, const std::map<std::string, int>& snp_name_map) {
    QtlFile qtl;

    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    std::string name, remainder;
    double effect = 0.0;
    LOGGER << "Reading a list of SNPs (as causal variants) from [" + filename + "]." << std::endl;
    std::map<std::string, int>::const_iterator iter, end = snp_name_map.end();
    std::vector<std::string> fields;
    while (input) {
        input >> name;
        if (input.eof()) break;
        iter = snp_name_map.find(name);
        if (std::getline(input, remainder) && split_fields(remainder, fields, " \t\n") > 0) {
            qtl.have_effects_.push_back(1);
            effect = atof(fields[0].c_str());
            if (std::fabs(effect) > 1e5) {
                LOGGER.e(0, "invalid effect size specified for the causal variant [" + remainder + "].");
            }
        } else {
            qtl.have_effects_.push_back(0);
            effect = 0.0;
        }
        if (iter != end) {
            qtl.names_.push_back(name);
            qtl.positions_.push_back(iter->second);
            qtl.effects_.push_back(effect);
        }
    }
    std::vector<std::string> names = qtl.names_;
    std::stable_sort(names.begin(), names.end());
    names.erase(std::unique(names.begin(), names.end()), names.end());
    input.close();

    if (names.size() < qtl.names_.size()) LOGGER.e(0, "there are duplicated SNP IDs.");
    LOGGER << qtl.positions_.size() << " SNPs (as causal variants) to be included from [" + filename + "]." << std::endl;
    return qtl;
}

void gwas_simulation::write_parameters(const std::vector<std::string>& qtl_names,
                                       const std::vector<int>& qtl_positions,
                                       const std::vector<double>& qtl_effects,
                                       const std::vector<std::string>& reference_alleles,
                                       const std::vector<double>& mu, const std::string& output_prefix) {
    const std::string filename = output_prefix + ".par";
    std::ofstream output(filename.c_str());
    if (!output) LOGGER.e(0, "cannot open par file [" + filename + "] to write!");
    output << "QTL\tRefAllele\tFrequency\tEffect" << std::endl;
    for (std::size_t i = 0; i < qtl_effects.size(); i++) {
        output << qtl_names[i] << "\t" << reference_alleles[qtl_positions[i]] << "\t"
               << 0.5 * mu[qtl_positions[i]] << "\t" << qtl_effects[i] << std::endl;
    }
    output.close();
    LOGGER << "Simulated QTL effect(s) have been saved in [" + filename + "]." << std::endl;
}

void gwas_simulation::write_phenotypes(const std::vector<std::vector<double>>& values,
                                       const std::vector<int>& keep,
                                       const std::vector<std::string>& family_ids,
                                       const std::vector<std::string>& individual_ids,
                                       const std::string& output_prefix) {
    const std::string filename = output_prefix + ".phen";
    std::ofstream output(filename.c_str());
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    for (std::size_t i = 0; i < keep.size(); i++) {
        output << family_ids[keep[i]] << " " << individual_ids[keep[i]] << " ";
        for (const std::vector<double>& column : values) output << column[i] << " ";
        output << std::endl;
    }
    output.close();
}

void gwas_simulation::run(const Input& input) {
    const bool case_control = input.case_count_ > 0 || input.control_count_ > 0;
    double genetic_variance = 0.0;
    double environmental_variance = 1.0;
    std::vector<double> genetic(input.keep_.size());
    if (input.heritability_ > 0.0) {
        for (std::size_t i = 0; i < input.keep_.size(); i++) {
            for (std::size_t j = 0; j < input.qtl_effects_.size(); j++) {
                genetic[i] += input.genotypes_(i, j) * input.qtl_effects_[j];
            }
        }
        genetic_variance = stat_lib::var(genetic);
        environmental_variance = genetic_variance * (1.0 / input.heritability_ - 1.0);
    }
    const double environmental_sd = std::sqrt(environmental_variance);

    write_parameters(input.qtl_names_, input.qtl_positions_, input.qtl_effects_,
                     input.reference_alleles_, input.mu_, input.output_prefix_);

    LOGGER << "Simulating GWAS based on the real genotyped data with " << input.replicates_ << " replicate(s) ..." << std::endl;
    std::vector<std::vector<double>> values(input.replicates_);
    int case_buffer = 0;
    int control_buffer = 0;
    for (int i = 0; i < input.replicates_; i++) {
        values[i].resize(input.keep_.size());
        for (std::size_t j = 0; j < input.keep_.size(); j++) {
            if (input.heritability_ < 1.0) values[i][j] = genetic[j] + environmental_sd * input.normal_();
            else values[i][j] = genetic[j];
        }
        if (case_control) {
            case_buffer = 0;
            control_buffer = 0;
            std::vector<double> sorted(values[i]);
            std::stable_sort(sorted.begin(), sorted.end());
            const auto num_controls = static_cast<int>(input.total_individuals_ * (1.0 - input.prevalence_));
            const double threshold = 0.5 * (sorted[num_controls] + sorted[num_controls - 1]);
            for (std::size_t j = 0; j < input.keep_.size(); j++) {
                if (values[i][j] > threshold) {
                    if (case_buffer < input.case_count_) {
                        values[i][j] = 2;
                        case_buffer++;
                    } else {
                        values[i][j] = -9;
                    }
                } else {
                    if (control_buffer < input.control_count_) {
                        values[i][j] = 1;
                        control_buffer++;
                    } else {
                        values[i][j] = -9;
                    }
                }
            }
        }
    }

    if (!input.em_bayes_b_) {
        write_phenotypes(values, input.keep_, input.family_ids_, input.individual_ids_, input.output_prefix_);
        if (case_control) {
            LOGGER << "Simulated " << case_buffer << " cases and " << input.control_count_
                   << " controls have been saved in [" + input.output_prefix_ + ".phen" + "]." << std::endl;
        } else {
            LOGGER << "Simulated phenotypes of " << input.keep_.size()
                   << " individuals have been saved in [" + input.output_prefix_ + ".phen" + "]." << std::endl;
        }
        return;
    }

    const std::string filename = input.output_prefix_ + ".emb";
    std::ofstream output(filename.c_str());
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    LOGGER << "Saving the simulated data to the file [" + filename + "] (in emBayesB format)." << std::endl;
    for (std::size_t i = 0; i < input.keep_.size(); i++) {
        if (values[0][i] == -9) continue;
        output << input.individual_ids_[input.keep_[i]] << " " << genetic[i] << " " << values[0][i] << std::endl;
        for (std::size_t j = 0; j < input.include_.size(); j++) {
            if (input.snp1_[input.include_[j]][input.keep_[i]] && !input.snp2_[input.include_[j]][input.keep_[i]]) {
                output << input.mu_[input.include_[j]] << " ";
            } else {
                output << static_cast<double>(input.snp1_[input.include_[j]][input.keep_[i]] +
                                              input.snp2_[input.include_[j]][input.keep_[i]])
                       << " ";
            }
        }
        output << std::endl;
    }
    output.close();
    LOGGER << "Simulated data (" << input.keep_.size() << " individuals and " << input.include_.size()
           << " SNPs) has been saved in [" + filename + "]." << std::endl;
}
