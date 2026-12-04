#pragma once

#include <Eigen/Dense>

#include <istream>
#include <map>
#include <string>
#include <vector>

namespace summary_file {
void init_meta_snp_map(const std::vector<std::string>& snp_list,
                       std::map<std::string, int>& snp_name_map,
                       std::vector<std::string>& snp_name,
                       std::vector<int>& remain_snp);
void update_meta_snp(std::map<std::string, int>& snp_name_map,
                     std::vector<std::string>& snp_name,
                     std::vector<int>& snp_remain);
void update_mtcojo_snp_rm(const std::vector<std::string>& adjusted_snps,
                          std::map<std::string, int>& snp_id_map,
                          std::vector<int>& remain_snp_indx);
std::vector<std::string> read_snp_list_txt(std::istream& input,
                                           const std::string& filename,
                                           std::map<std::string, int>& snp_name_map,
                                           double threshold);
std::vector<std::string> read_snp_list_gz(std::istream& input,
                                          const std::string& filename,
                                          std::map<std::string, int>& snp_name_map,
                                          double threshold);
template <typename Scalar>
std::vector<std::string> remove_freq_diff_snps(
    const std::vector<std::string>& meta_snp_name,
    const std::vector<int>& meta_snp_remain,
    const std::map<std::string, int>& snp_name_map,
    const std::vector<double>& ref_freq,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& meta_freq,
    const std::vector<std::vector<bool>>& snp_flag,
    int ntrait, double freq_thresh, const std::string& outfile_name);
template <typename Scalar>
std::vector<std::string> remove_bad_snps(
    const std::vector<std::string>& snp_name,
    const std::vector<int>& snp_remain,
    const std::vector<std::vector<bool>>& snp_flag,
    std::vector<std::vector<std::string>>& snp_a1,
    std::vector<std::vector<std::string>>& snp_a2,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snp_freq,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snp_b,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snp_se,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snp_pval,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snp_n,
    const std::map<std::string, int>& plink_snp_name_map,
    const std::vector<std::string>& snp_ref_a1,
    const std::vector<std::string>& snp_ref_a2,
    int ntarget, int ncovar, const std::string& outfile_name);
template <typename Scalar>
double read_single_trait_txt(std::istream& input, const std::string& filename,
                             const std::map<std::string, int>& id_map,
                             std::vector<std::string>& snp_a1, std::vector<std::string>& snp_a2,
                             Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_freq,
                             Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_b,
                             Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_se,
                             Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_pval,
                             Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_n,
                             std::vector<bool>& snp_flag);
template <typename Scalar>
double read_single_trait_gz(std::istream& input, const std::string& filename,
                            const std::map<std::string, int>& id_map,
                            std::vector<std::string>& snp_a1, std::vector<std::string>& snp_a2,
                            Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_freq,
                            Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_b,
                            Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_se,
                            Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_pval,
                            Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_n,
                            std::vector<bool>& snp_flag);

extern template std::vector<std::string> remove_freq_diff_snps<double>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::map<std::string, int>&, const std::vector<double>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::vector<std::vector<bool>>&, int, double, const std::string&);
extern template std::vector<std::string> remove_freq_diff_snps<float>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::map<std::string, int>&, const std::vector<double>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::vector<std::vector<bool>>&, int, double, const std::string&);
extern template std::vector<std::string> remove_bad_snps<double>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::vector<std::vector<bool>>&, std::vector<std::vector<std::string>>&,
    std::vector<std::vector<std::string>>&,
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::map<std::string, int>&, const std::vector<std::string>&,
    const std::vector<std::string>&, int, int, const std::string&);
extern template std::vector<std::string> remove_bad_snps<float>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::vector<std::vector<bool>>&, std::vector<std::vector<std::string>>&,
    std::vector<std::vector<std::string>>&,
    Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::map<std::string, int>&, const std::vector<std::string>&,
    const std::vector<std::string>&, int, int, const std::string&);
extern template double read_single_trait_txt<double>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, std::vector<bool>&);
extern template double read_single_trait_txt<float>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, std::vector<bool>&);
extern template double read_single_trait_gz<double>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, std::vector<bool>&);
extern template double read_single_trait_gz<float>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, std::vector<bool>&);
} // namespace summary_file
