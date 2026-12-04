#pragma once

#include <Eigen/Dense>

#include <map>
#include <string>
#include <vector>

class SummaryData {
  public:
    int expo_num_ = 0;
    int outcome_num_ = 0;
    int n_gsmr_rst_item_ = 5;
    int gsmr_beta_version_ = 0;
    Eigen::MatrixXd r_pheno_sample_;
    std::vector<std::string> gwas_trait_name_;
    std::vector<std::vector<bool>> snp_val_flag_;

    std::string target_pheno_name_;
    std::vector<std::string> meta_snp_name_;
    std::vector<int> meta_remain_snp_;
    std::map<std::string, int> meta_snp_name_map_;
    std::vector<std::string> covar_pheno_name_;
    std::vector<std::string> meta_snp_a1_;
    std::vector<std::string> meta_snp_a2_;
    Eigen::MatrixXd meta_snp_freq_;
    Eigen::MatrixXd meta_snp_b_;
    Eigen::MatrixXd meta_snp_se_;
    Eigen::MatrixXd meta_snp_pval_;
    Eigen::MatrixXd meta_snp_n_o_;
    Eigen::VectorXd meta_vp_trait_;
    std::vector<double> meta_popu_prev_;
    std::vector<double> meta_smpl_prev_;

    void init_meta_snp_map(std::vector<std::string> snplist, std::map<std::string, int>& snp_name_map, std::vector<std::string>& snp_name, std::vector<int>& remain_snp);
    static void init_gwas_variable(std::vector<std::vector<std::string>>& snp_a1, std::vector<std::vector<std::string>>& snp_a2, Eigen::MatrixXd& snp_freq, Eigen::MatrixXd& snp_b, Eigen::MatrixXd& snp_se, Eigen::MatrixXd& snp_pval, Eigen::MatrixXd& snp_n, int trait_count, int snp_count);
    void update_meta_snp_list(std::vector<std::string>& snplist, std::map<std::string, int> snp_id_map);
    void update_meta_snp_map(std::vector<std::string> snplist, std::map<std::string, int>& snp_id_map, std::vector<std::string>& snp_id, std::vector<int>& snp_indx, bool indx_flag);
    void update_meta_snp(std::map<std::string, int>& snp_name_map, std::vector<std::string>& snp_name, std::vector<int>& snp_remain);
    void update_mtcojo_snp_rm(std::vector<std::string> adjusted_snps, std::map<std::string, int>& snp_id_map, std::vector<int>& remain_snp_indx);

    std::vector<std::string> read_snp_metafile_txt(std::string metafile, std::map<std::string, int>& gws_snp_name_map, double thresh);
    std::vector<std::string> read_snp_metafile_gz(std::string metafile, std::map<std::string, int>& gws_snp_name_map, double thresh);
    double read_single_metafile_txt(std::string metafile, std::map<std::string, int> id_map, std::vector<std::string>& snp_a1, std::vector<std::string>& snp_a2, Eigen::VectorXd& snp_freq, Eigen::VectorXd& snp_b, Eigen::VectorXd& snp_se, Eigen::VectorXd& snp_pval, Eigen::VectorXd& snp_n, std::vector<bool>& snp_flag);
    double read_single_metafile_gz(std::string metafile, std::map<std::string, int> id_map, std::vector<std::string>& snp_a1, std::vector<std::string>& snp_a2, Eigen::VectorXd& snp_freq, Eigen::VectorXd& snp_b, Eigen::VectorXd& snp_se, Eigen::VectorXd& snp_pval, Eigen::VectorXd& snp_n, std::vector<bool>& snp_flag);
};

void read_gsmr_file_list(std::string gsmr_file_list, std::vector<std::string>& pheno_name, std::vector<std::string>& pheno_file, std::vector<double>& popu_prev, std::vector<double>& smpl_prev);
void read_metafile_list(std::string mtcojolist_file, std::string& target_pheno, std::string& target_pheno_file, std::vector<std::string>& covar_pheno, std::vector<std::string>& covar_pheno_file, std::vector<double>& popu_prev, std::vector<double>& smpl_prev);
