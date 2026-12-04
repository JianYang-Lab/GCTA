/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   FastFAM regression

   Depends on the class of genotype

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once

#include "analysis/grm/SparseGRM.h"

#include "infra/numeric_backend.h"

#include <Eigen/Dense>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>

#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <string>
#include <vector>

class Geno;
class Marker;
class Pheno;

class FastFAM {
  public:
    FastFAM();
    ~FastFAM();

    void calculate_fam(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index);
    void calculate_grammar(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index);
    void calculate_gwa(uintptr_t* geno, const std::vector<uint32_t>& marker_index);
    void calculate_gwa_marker(uintptr_t* geno, const std::vector<uint32_t>& marker_index);
    void calculate_gwa_2df(uintptr_t* geno, const std::vector<uint32_t>& marker_index);
    void calculate_gwa_2df_marker(uintptr_t* geno, const std::vector<uint32_t>& marker_index);
    void calculate_gwa_2df_sandwich(uintptr_t* geno, const std::vector<uint32_t>& marker_index);
    void calculate_gwa_2df_sandwich_marker(uintptr_t* geno, const std::vector<uint32_t>& marker_index);
    void calculate_mixed_2df(uintptr_t* geno, const std::vector<uint32_t>& marker_index);
    void calculate_mixed_2df_sandwich(uintptr_t* geno, const std::vector<uint32_t>& marker_index);
    void output_res(const std::vector<uint8_t>& is_valids, const std::vector<uint32_t> marker_index);
    void output_res_2df(const std::vector<uint8_t>& is_valids, const std::vector<uint32_t> marker_index);

    void gen_rand_y(uint64_t* genobuf, int marker_count);
    void est_beta(uint64_t* genobuf, int marker_count);

    double mcreml(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& is_sig);
    double sp_reml(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& is_sig);
    double sp_reml_2df(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& is_sig, const double rho, double& log_likelihood);

    void condition_covar_reg(Eigen::Ref<Eigen::VectorXd> pheno);
    void condition_covar_bin_reg(Eigen::Ref<Eigen::VectorXd> adjusted_pheno);

    static int register_option(std::map<std::string, std::vector<std::string>>& options_in);
    static void process_main();
    void process_fam(std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> call_backs);

  private:
    Pheno* pheno_;
    Marker* marker_;
    Geno* geno_;
    uint32_t num_indi_;
    int num_covar_;
    int numi_indi_;
    uint32_t num_marker_;
    uint32_t num_finished_marker_ = 0;
    float* beta_ = nullptr;
    float* se_ = nullptr;
    double* pval_ = nullptr;
    double* padj_ = nullptr;
    uint8_t* r_converge_ = nullptr;
    uint32_t* count_markers_ = nullptr;
    float* af_ = nullptr;
    float* info_ = nullptr;
    bool b_out_res_all_ = false;
    double* p_geno_ = nullptr;
    double* p_interaction_ = nullptr;
    float* beta_geno_ = nullptr;
    float* beta_interaction_ = nullptr;
    float* se_geno_ = nullptr;
    float* se_interaction_ = nullptr;
    float* cov_geno_interaction_ = nullptr;
    float* score_geno_ = nullptr;
    float* score_interaction_ = nullptr;
    float* score_ = nullptr;

    bool fam_flag_;
    Eigen::MatrixXd covariate_pseudo_inverse_, covar_;
    bool covar_flag_ = false;
    bool has_envir_ = false;
    bool b_grammar_ = false;
    int num_grammar_markers_;
    Eigen::VectorXd inverse_variance_phenotype_;
    Eigen::VectorXd inverse_variance_phenotype_scaled_;
    double grammar_gamma_;
    uint64_t finished_rand_marker_ = 0;
    Eigen::ConjugateGradient<SpMat, Eigen::Lower | Eigen::Upper> solver_;
    void grammar_func(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index);
    void decode_geno_block(uintptr_t* geno, const std::vector<uint32_t>& marker_index, int start, int count,
                           Eigen::MatrixXd& genotype_matrix, std::vector<uint8_t>& is_valids);
    std::vector<double> v_chisq_;
    std::vector<double> grammar_gamma_estimates_;
    std::vector<uint8_t> b_valids_;

    // REML
    std::vector<SpMat, Eigen::aligned_allocator<SpMat>> components_;
    void log_lreml(const Eigen::Ref<const Eigen::VectorXd> pheno_values, const std::vector<double>& varcomp, double& log_l, double* hinv = nullptr);

    void load_model();

    SpMat inverse_variance_;
    std::vector<double> phenos_;
    Eigen::VectorXd pheno_vec_;
    Eigen::VectorXd envir_vec_;
    Eigen::VectorXd envir_vec_scaled_;
    Eigen::VectorXd raw_pheno_vec_;
    double variance_residual_saved_;

    void inverse_fam(SpMat& fam, double variance_genetic, double variance_residual);
    void make_ih(Eigen::MatrixXd& covariate_matrix);
    void grammar(SpMat& fam, double variance_genetic, double variance_residual);

    static std::map<std::string, std::string> options_;
    static std::map<std::string, double> options_d_;
    static std::vector<std::string> process_functions_;
    double fit_reml(double logdet, const SpMat& fam, const Eigen::VectorXd& pheno_values);

    // for BOLT reml
    Eigen::MatrixXd rand_y_;
    Eigen::MatrixXd rand_beta_;
    Eigen::MatrixXd rand_e_;

    Eigen::MatrixXd random_inverse_variance_phenotype_;
    Eigen::VectorXd reml_inverse_variance_phenotype_;

    Eigen::MatrixXd rand_est_beta_;
    Eigen::VectorXd pheno_est_beta_;
    uint64_t finished_boltreml_marker_ = 0;

    int mc_trails_;

    bool b_save_bin_ = false;
    bool b_no_save_marker_ = false;
    bool has_info_ = false;
    std::string s_file_name_;

    std::ofstream os_out_;
    FILE* b_out_ = nullptr;
    std::vector<char> os_buf_;
    uint32_t num_marker_output_ = 0;

    uint32_t seed_;

    // binary
    bool b_binary_ = false;
    void load_bin_model();
    Eigen::VectorXd pheno_vec_mu_;

    static bool covar_glm(const Eigen::VectorXd& pheno_vec, const Eigen::MatrixXd& covar, Eigen::Ref<Eigen::VectorXd> fixed_effects, int max_iter = 200, double thresh = 1e-6);
    void init_binary(const SpMat& fam);
    Eigen::SimplicialLDLT<SpMat> solver_v_;
    Eigen::MatrixXd inverse_variance_covariates_;
    Eigen::MatrixXd fixed_effect_estimator_;
    Eigen::VectorXd mu_;
    Eigen::VectorXd d_wp_;

    bool b_glmm_exact_ = false;
    double bin_gamma_;
    double tao_val_;
    double spa_cut_off_ = 2;
    void est_bin_gamma();
    void bin_grammar_func(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index);
    void calculate_spa(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index);
    void calculate_spa_marker(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index);
    void get_x(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index);
    bool bin_grid_reml(const SpMat& fam, Eigen::Ref<Eigen::VectorXd> fixed_effects, int max_iter, double threshold);
    double bin_log_l(double cur_tao, const SpMat& fam, const SpMat& weight_matrix, const Eigen::Ref<Eigen::VectorXd> response, const Eigen::Ref<Eigen::MatrixXd> design_matrix);

    void output_res_spa(const std::vector<uint8_t>& is_valids, const std::vector<uint32_t> marker_index);
    float* test_statistic_ = nullptr;
    float* test_standard_error_ = nullptr;

    void init_var();
    bool b_precise_covar_ = false;

    // gene
    void process_fam_reg();
    Eigen::MatrixXd g_x_;
    Eigen::VectorXd g_af_;
    Eigen::VectorXd g_n_;
    int num_gene_index_;
};
