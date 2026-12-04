#pragma once

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

namespace population {
template <typename Scalar>
using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;

template <typename Scalar>
using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

struct MuInput {
    const std::vector<int>& keep_;
    const std::vector<int>& include_;
    const std::vector<int>& sex_;
    const std::vector<int>& chromosomes_;
    int autosome_count_;
    bool dosage_;
    const std::vector<std::vector<bool>>& snp1_;
    const std::vector<std::vector<bool>>& snp2_;
    const std::vector<std::vector<float>>& geno_dose_;
    const std::vector<std::string>& second_alleles_;
    const std::vector<std::string>& reference_alleles_;
    int snp_count_;
};

struct MuResult {
    std::vector<double> mu_;
    bool missing_sex_on_x_ = false;
};

MuResult calculate_mu(const MuInput& input);

struct PaaInput {
    const std::vector<int>& include_;
    const std::vector<int>& keep_;
    const std::vector<std::vector<bool>>& snp1_;
    const std::vector<std::vector<bool>>& snp2_;
    const std::map<std::string, int>& snp_name_map_;
    const std::vector<std::string>& reference_alleles_;
    const std::vector<double>& mu_;
    const std::vector<std::string>& family_ids_;
    const std::vector<std::string>& individual_ids_;
};

struct IbcInput {
    const std::vector<int>& include_;
    const std::vector<int>& keep_;
    const std::vector<std::vector<bool>>& snp1_;
    const std::vector<std::vector<bool>>& snp2_;
    const std::vector<std::string>& second_alleles_;
    const std::vector<std::string>& reference_alleles_;
    const std::vector<double>& mu_;
    const std::vector<std::string>& family_ids_;
    const std::vector<std::string>& individual_ids_;
};

struct SubpopulationMapping {
    std::vector<std::string> labels_;
    std::vector<std::string> names_;
};

struct FstInput {
    const std::vector<int>& include_;
    const std::vector<int>& keep_;
    const std::vector<std::vector<bool>>& snp1_;
    const std::vector<std::vector<bool>>& snp2_;
    const std::vector<std::string>& first_alleles_;
    const std::vector<std::string>& reference_alleles_;
    const std::vector<double>& mu_;
    const std::vector<int>& chromosomes_;
    const std::vector<std::string>& snp_names_;
    const std::vector<int>& positions_;
    const Eigen::MatrixXd& design_;
    const std::vector<std::string>& subpopulation_names_;
};

void write_paa(const std::string& ancestral_allele_file, const PaaInput& input,
               const std::string& output_prefix);
void write_ibc(bool all_estimators, const IbcInput& input, const std::string& output_prefix);
template <typename Scalar>
void standardize_subpopulations(Eigen::MatrixXf& genotypes, Vector<Scalar>& sd_snp,
                                const Matrix<Scalar>& design,
                                const std::vector<int>& include,
                                const std::vector<double>& mu, bool dosage,
                                bool divide_by_std, bool miss_with_mu);
void scale_chromosome_x(Eigen::MatrixXf& genotypes, const std::vector<int>& sex,
                        const std::vector<int>& keep, bool miss_with_mu);
SubpopulationMapping map_subpopulations(const std::vector<std::string>& family_ids,
                                        const std::vector<std::string>& individual_ids,
                                        const std::vector<int>& keep,
                                        const std::vector<std::string>& ids,
                                        const std::vector<std::vector<std::string>>& label_rows);
void write_fst(const FstInput& input, const std::string& output_prefix);

extern template void standardize_subpopulations<float>(
    Eigen::MatrixXf&, Vector<float>&, const Matrix<float>&,
    const std::vector<int>&, const std::vector<double>&, bool, bool, bool);
extern template void standardize_subpopulations<double>(
    Eigen::MatrixXf&, Vector<double>&, const Matrix<double>&,
    const std::vector<int>&, const std::vector<double>&, bool, bool, bool);
} // namespace population
