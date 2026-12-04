#pragma once

#include <Eigen/Dense>

#include <functional>
#include <iosfwd>
#include <map>
#include <string>
#include <vector>

namespace pc_adjust {
struct Input {
    const std::vector<int>& include_;
    const std::vector<int>& chromosomes_;
    const std::vector<int>& positions_;
    const Eigen::MatrixXd& meta_beta_;
    const Eigen::MatrixXd& meta_n_;
    const std::vector<double>& eigenvalues_;
    int sample_count_;
    int window_size_;
};

struct AdjustedRecord {
    std::string snp_;
    std::string a1_;
    std::string a2_;
    double freq_;
    double beta_;
    double se_;
    double pval_;
    double sample_size_;
    double adjusted_beta_;
    double bzx_;
};

void write_adjusted(std::ostream& out, const std::vector<AdjustedRecord>& records);
void read_first_column(std::istream& input, const std::function<void(int)>& warn,
                       const std::function<void(const std::string&)>& consume);
void adjust(const Input& input,
            const std::function<void(int, Eigen::VectorXd&)>& read_genotype,
            const Eigen::VectorXd& bzy, const Eigen::VectorXd& bxy_hat,
            Eigen::VectorXd& bzy_adj, Eigen::VectorXd& bzx_hat);
int window_end(int start, const std::vector<int>& remain, const std::vector<int>& chromosomes,
               const std::vector<int>& positions, int window_size);
std::vector<std::string> update_snp_freq(const std::vector<std::string>& meta_names,
                                         const std::vector<int>& remain,
                                         const std::map<std::string, int>& snp_name_map,
                                         const std::vector<double>& reference_freq,
                                         Eigen::MatrixXd& meta_freq,
                                         const std::vector<std::vector<bool>>& snp_flags, int npheno);
void restrict_effects(const std::map<std::string, int>& meta_snp_name_map,
                      const std::vector<std::string>& snp_names, const std::vector<int>& remain,
                      Eigen::MatrixXd& freq, Eigen::MatrixXd& beta, Eigen::MatrixXd& se,
                      Eigen::MatrixXd& sample_sizes, Eigen::VectorXd& bzy, Eigen::VectorXd& bzy_se,
                      Eigen::VectorXd& bzy_n, int ncovar);
double estimate_sample_size(const std::vector<int>& remain, const Eigen::VectorXd& freq,
                            const Eigen::VectorXd& beta, const Eigen::VectorXd& se,
                            Eigen::VectorXd& sample_sizes, double phenotypic_variance);
double estimate_pc_effect(const std::vector<int>& remain, const Eigen::VectorXd& bzy,
                          const Eigen::VectorXd& bzy_freq, Eigen::VectorXd& bzx,
                          const Eigen::VectorXd& bzx_freq, const Eigen::VectorXd& bzx_n,
                          double n_o, int total_marker_count, double eigenvalue);
} // namespace pc_adjust
