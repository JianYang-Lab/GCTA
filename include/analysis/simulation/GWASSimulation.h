#pragma once

#include <Eigen/Dense>

#include <functional>
#include <map>
#include <string>
#include <vector>

namespace gwas_simulation {
using NormalGenerator = std::function<double()>;

struct QtlFile {
    std::vector<std::string> names_;
    std::vector<int> positions_;
    std::vector<double> effects_;
    std::vector<int> have_effects_;
};

struct Input {
    int replicates_;
    int case_count_;
    int control_count_;
    int total_individuals_;
    double heritability_;
    double prevalence_;
    bool em_bayes_b_;
    const std::vector<std::string>& qtl_names_;
    const std::vector<int>& qtl_positions_;
    const std::vector<double>& qtl_effects_;
    const Eigen::MatrixXf& genotypes_;
    const std::vector<int>& keep_;
    const std::vector<int>& include_;
    const std::vector<std::string>& reference_alleles_;
    const std::vector<std::string>& family_ids_;
    const std::vector<std::string>& individual_ids_;
    const std::vector<double>& mu_;
    const std::vector<std::vector<bool>>& snp1_;
    const std::vector<std::vector<bool>>& snp2_;
    const NormalGenerator& normal_;
    const std::string& output_prefix_;
};

QtlFile read_qtl_file(const std::string& filename,
                      const std::map<std::string, int>& snp_name_map);
void write_parameters(const std::vector<std::string>& qtl_names,
                      const std::vector<int>& qtl_positions,
                      const std::vector<double>& qtl_effects,
                      const std::vector<std::string>& reference_alleles,
                      const std::vector<double>& mu, const std::string& output_prefix);
void write_phenotypes(const std::vector<std::vector<double>>& values,
                      const std::vector<int>& keep,
                      const std::vector<std::string>& family_ids,
                      const std::vector<std::string>& individual_ids,
                      const std::string& output_prefix);
void run(const Input& input);
} // namespace gwas_simulation
