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

#include "data/individual/Covar.h"
#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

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

class FastFAM {
  public:
    // Association action requested by the typed options. The final test style
    // still follows the legacy runtime fam flag: a non-significant Vg estimate
    // or a model without a sparse GRM degrades to linear regression.
    enum class Mode {
        None,      // no association action
        LR,        // --fastGWA-lr
        Grammar,   // --fastGWA-mlm (GRAMMAR-Gamma MLM)
        Exact,     // --fastGWA-mlm-exact
        Binary,    // --fastGWA-mlm-binary (GLMM + SPA)
        LoadModel, // --load-model; test style comes from the model file
    };

    // Typed configuration for a directly constructed FastFAM run. Numeric
    // fields are consumed as doubles exactly as given; unknown inverse-method
    // and Vg-estimator spellings keep the legacy runtime errors.
    struct Options {
        // Reader construction; the direct path never touches reader static
        // registration state.
        Pheno::Options pheno_input_;
        Marker::Options marker_input_;
        Geno::Options geno_input_;
        Covar::Options covar_input_;

        Mode mode_ = Mode::None;
        std::string out_prefix_;               // legacy options_["out"]: <out>.fastGWA
        std::string grm_sparse_prefix_;        // --grm-sparse ("grmsparse_file")
        std::string load_model_prefix_;        // --load-model ("model_file")
        std::string load_inv_prefix_;          // --load-inv ("inv_file")
        std::string inverse_method_ = "ldlt";  // ("inv_method")
        std::string vg_estimator_ = "REML";    // ("VgEstMethod")
        bool has_fixed_ge_ = false;            // --ge given
        double fixed_genetic_variance_ = 0.0;  // --ge <G>, kept as parsed
        double fixed_residual_variance_ = 0.0; // --ge <E>, kept as parsed
        bool envir_ = false;                   // --envir; also raised by load-model
        bool model_only_ = false;              // --model-only
        bool save_inverse_ = false;            // --save-inv
        bool save_residual_ = false;           // --save-fastGWA-mlm-residual
        bool save_binary_ = false;             // --save-bin
        bool no_filter_ = false;               // --nofilter
        bool save_pheno_ = false;              // --save-pheno
        bool joint_covar_ = false;             // --joint-covar ("adj_covar")
        bool force_gwa_ = false;               // --force-gwa
        bool reml_detail_ = false;             // --reml-detail
        double h2_limit_ = 1.6;                // --h2-limit
        uint32_t seed_ = 0;                    // --seed (0: derive from the phenotype seed)
        bool rel_only_ = false;                // --rel-only
        double cv_threshold_ = 0.1;            // --cv-threshold
        double tao_start_ = 0.0;               // --tao-start
        bool optimal_rho_ = false;             // --optimal-rho
        bool no_sandwich_ = false;             // --noSandwich
        double grid_size_ = 11;                // --grid-size
        bool c_inf_ = false;                   // --c-inf
        bool c_inf_no_filter_ = false;         // --c-inf-no-filter
        bool burden_test_ = false;             // --burden ("regiontest")
        std::string set_list_;                 // --set-list ("geneset")
    };

    FastFAM();
    explicit FastFAM(const Options& options);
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
    static void process_main(const Options& options);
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

    // Runtime view of the typed options under the legacy keys. Instance state
    // generated by the constructor from FastFAM::Options and mutated only by
    // model loading; no static option map is read on a direct run.
    std::map<std::string, std::string> options_;
    std::map<std::string, double> options_d_;

    // Legacy v2 registration adapter state, written by register_option and
    // read only by legacy_options().
    static std::map<std::string, std::string> s_legacy_options_;
    static std::map<std::string, double> s_legacy_options_d_;
    static std::vector<std::string> s_legacy_process_functions_;
    static std::vector<Mode> s_legacy_modes_;
    static bool s_legacy_model_bin2_;
    static Options legacy_options();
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
