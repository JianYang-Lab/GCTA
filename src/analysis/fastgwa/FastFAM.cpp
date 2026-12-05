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
#include "infra/numeric_backend.h"

#include "analysis/fastgwa/FastFAM.h"

#include "analysis/fastbat/SPA.h"
#include "analysis/grm/SparseGRM.h"
#include "analysis/he/HE.h"
#include "analysis/stat/StatLib.h"

#include "cli/OptionFile.h"

#include "data/individual/Covar.h"
#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include "infra/Logger.h"
#include "infra/matrix_inverse.h"
#include "infra/vector_utils.h"

#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/join.hpp>
#include <boost/random.hpp>
#include <boost/random/normal_distribution.hpp>
#include <omp.h>

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <ios>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <ostream>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

struct InvItem {
    int32_t row_;
    int32_t col_;
    double val_;
};

struct MDLHeader {
    char magic_[5];
    uint32_t num_indi_;
    bool fam_flag_;
    bool is_grammar_;
    uint64_t pheno_vec_start_;
    bool covar_flag_;
    uint64_t covar_vec_start_;
    uint32_t covar_vec_cols_;
    uint64_t inverse_variance_start_;
    uint32_t inverse_variance_items_;
    double grammar_gamma_;
    bool has_envir_;
    double variance_residual_saved_;
    uint64_t envir_vec_start_;
};

std::map<std::string, std::string> FastFAM::s_legacy_options_;
std::map<std::string, double> FastFAM::s_legacy_options_d_;
std::vector<std::string> FastFAM::s_legacy_process_functions_;
std::vector<FastFAM::Mode> FastFAM::s_legacy_modes_;
bool FastFAM::s_legacy_model_bin2_ = false;

void FastFAM::load_bin_model() {
    LOGGER << "Loading saved GLM model file prefixed with [" << options_["model_file"] << "]..." << std::endl;
    LOGGER << "Note: phenotype, covariates, sparse GRM and association test methods are included in the model file, thus these flags will be ignored." << std::endl;
    std::string model_file = options_["model_file"] + ".mdl";

    std::string id_file = model_file + ".id";
    std::vector<std::string> model_ids = Pheno::read_sublist(id_file);
    num_indi_ = model_ids.size();

    uint32_t sample_keep_geno = pheno_->count_keep();
    std::vector<std::string> sample_ids = pheno_->get_id(0, sample_keep_geno - 1, "\t");
    std::vector<uint32_t> id1, id2;
    common_indices_sorted_first(sample_ids, model_ids, id1, id2);
    if (id2.size() != num_indi_) {
        LOGGER.e(0, "some sample IDs in the saved model file do not exist in the genotype file.");
    }

    pheno_->filter_keep_index(id1);
    LOGGER << "  " << num_indi_ << " valid individuals to be included." << std::endl;

    fam_flag_ = true;
    covar_flag_ = true;
    if (fam_flag_) {
        options_["grmsparse_file"] = "demo";
    }

    std::string bin_file = model_file + ".bin2";
    FILE* ibin = fopen(bin_file.c_str(), "rb");
    if (!ibin) {
        LOGGER.e(0, "can't open file [" + bin_file + "] to read.");
    }
    char magic[5];
    if (fread(magic, sizeof(char), 5, ibin) != 5) {
        LOGGER.e(0, "can't read magic number.");
    }
    if (strcmp(magic, "fGLM") != 0) {
        LOGGER.e(0, "wrong header in [" + bin_file + "]. This file can only be generated from GCTA.");
    }

    uint32_t num_indi2;
    if (fread(&num_indi2, sizeof(uint32_t), 1, ibin) != 1) {
        LOGGER.e(0, "can't read sample size.");
    }
    if (num_indi_ != num_indi2) {
        LOGGER.e(0, "incorrect number of individuals in [" + bin_file + "]. This file can only be generated from GCTA.");
    }

    uint32_t covar_col;
    if (fread(&covar_col, sizeof(uint32_t), 1, ibin) != 1) {
        LOGGER.e(0, "can't read number of covariates in [" + bin_file + "]. This file can only be generated from GCTA.");
    }

    num_covar_ = covar_col;

    if (fread(&b_precise_covar_, sizeof(bool), 1, ibin) != 1) {
        LOGGER.e(0, "can't read covariate flag");
    }

    if (fread(&tao_val_, sizeof(double), 1, ibin) != 1) {
        LOGGER.e(0, "can't find tao value in [" + bin_file + "]. This file can only be generated from GCTA.");
    }

    if (fread(&grammar_gamma_, sizeof(double), 1, ibin) != 1) {
        LOGGER.e(0, "can't find c_inf in [" + bin_file + "]. This file can only be generated from GCTA.");
    }
    mu_.resize(num_indi_);
    pheno_vec_.resize(num_indi_);
    covar_.resize(num_indi_, covar_col);
    covariate_pseudo_inverse_.resize(covar_col, num_indi_);

    auto* temp_vec = new double[num_indi_];
    if (fread(temp_vec, sizeof(double), num_indi_, ibin) != num_indi_) {
        LOGGER.e(0, "failed to read mu.");
    }
    // switch order;
    for (std::size_t i = 0; i < num_indi_; i++) {
        mu_[i] = temp_vec[id2[i]];
    }

    if (fread(temp_vec, sizeof(double), num_indi_, ibin) != num_indi_) {
        LOGGER.e(0, "failed to read phenotype.");
    }
    // switch order;
    for (std::size_t i = 0; i < num_indi_; i++) {
        pheno_vec_[i] = temp_vec[id2[i]];
    }
    delete[] temp_vec;
    uint64_t num_covar_elements = (uint64_t)num_indi_ * covar_col;
    auto* temp_covar = new double[num_covar_elements];
    // covariate
    if (fread(temp_covar, sizeof(double), num_covar_elements, ibin) != num_covar_elements) {
        LOGGER.e(0, "failed to read covariates from the saved model.");
    }
    for (uint64_t i = 0; i < covar_col; i++) {
        uint64_t cur_base = i * num_indi_;
        for (uint64_t j = 0; j < num_indi_; j++) {
            covar_(j, i) = temp_covar[cur_base + id2[j]];
        }
    }
    // covariate pseudoinverse
    if (fread(temp_covar, sizeof(double), num_covar_elements, ibin) != num_covar_elements) {
        LOGGER.e(0, "failed to read H from the saved model.");
    }
    for (uint64_t i = 0; i < num_indi_; i++) {
        uint64_t cur_base = id2[i] * covar_col;
        for (uint64_t j = 0; j < covar_col; j++) {
            covariate_pseudo_inverse_(j, i) = temp_covar[cur_base + j];
        }
    }
    delete[] temp_covar;

    init_var();

    fclose(ibin);
    LOGGER << "  loaded successfully." << std::endl;
}

void FastFAM::load_model() {
    b_binary_ = false;
    LOGGER << "Loading saved model file prefixed with [" << options_["model_file"] << "]..." << std::endl;
    LOGGER << "Note: phenotype, covariates, sparse GRM and association test methods are included in the model file, thus these flags will be ignored." << std::endl;
    std::string model_file = options_["model_file"] + ".mdl";

    std::string id_file = model_file + ".id";
    std::vector<std::string> model_ids = Pheno::read_sublist(id_file);
    num_indi_ = model_ids.size();

    uint32_t sample_keep_geno = pheno_->count_keep();
    std::vector<std::string> sample_ids = pheno_->get_id(0, sample_keep_geno - 1, "\t");
    std::vector<uint32_t> id1, id2;
    common_indices_sorted_first(sample_ids, model_ids, id1, id2);
    if (id2.size() != num_indi_) {
        LOGGER.e(0, "Some sample IDs in the saved model file do not exist in genotype file!");
    }

    pheno_->filter_keep_index(id1);
    LOGGER << "  " << num_indi_ << " valid individuals to be included." << std::endl;

    MDLHeader head;
    std::string bin_file = model_file + ".bin";
    FILE* ibin = fopen(bin_file.c_str(), "rb");
    if (!ibin) {
        LOGGER.e(0, "can't open file [" + bin_file + "] to read.");
    }
    if (fread(&head, sizeof(MDLHeader), 1, ibin) != 1) {
        LOGGER.e(0, "can't read header in [" + bin_file + "].");
    }
    if (strcmp(head.magic_, "fGWA") != 0) {
        LOGGER.e(0, "incorrect header in [" + bin_file + "]. This file can only be generated from GCTA model.");
    }
    if (head.num_indi_ != model_ids.size()) {
        LOGGER.e(0, "the sample IDs in the saved model is different from that in genotype data file!");
    }
    fam_flag_ = head.fam_flag_;
    if (fam_flag_) {
        options_["grmsparse_file"] = "demo";
    }

    b_grammar_ = head.is_grammar_;
    if (fam_flag_ && b_grammar_) {
        options_["grammar"] = "yes";
    }

    covar_flag_ = head.covar_flag_;
    grammar_gamma_ = head.grammar_gamma_;

    has_envir_ = head.has_envir_;
    if (has_envir_) {
        options_["envir"] = "yes";
    }

    variance_residual_saved_ = head.variance_residual_saved_;

    // read the phenotype
    LOGGER << "  loading phenotypes..." << std::endl;
    double* pheno_p;
    auto* temp_p = new double[num_indi_];
    if (has_envir_) {
        inverse_variance_phenotype_.resize(num_indi_);
        pheno_p = inverse_variance_phenotype_.data();
    } else if ((fam_flag_ && (!b_grammar_)) || (!fam_flag_)) {
        pheno_vec_.resize(num_indi_);
        pheno_p = pheno_vec_.data();
    } else {
        inverse_variance_phenotype_scaled_.resize(num_indi_);
        pheno_p = inverse_variance_phenotype_scaled_.data();
    }
    fseek(ibin, head.pheno_vec_start_, SEEK_SET);
    if (fread(temp_p, sizeof(double), num_indi_, ibin) != num_indi_) {
        LOGGER.e(0, "failed to read phenotype from the saved model.");
    }
    // switch order;
    for (std::size_t i = 0; i < num_indi_; i++) {
        pheno_p[i] = temp_p[id2[i]];
    }
    delete[] temp_p;

    // read covariates
    LOGGER << "  loading covariates..." << std::endl;
    uint64_t num_covar_elements = (uint64_t)num_indi_ * head.covar_vec_cols_;
    fseek(ibin, head.covar_vec_start_, SEEK_SET);
    this->covar_.resize(num_indi_, head.covar_vec_cols_);
    auto* temp_covar = new double[num_covar_elements];
    if (fread(temp_covar, sizeof(double), num_covar_elements, ibin) != num_covar_elements) {
        LOGGER.e(0, "failed to read covariates from the saved model.");
    }
    for (uint64_t i = 0; i < head.covar_vec_cols_; i++) {
        uint64_t cur_base = i * num_indi_;
        for (uint64_t j = 0; j < num_indi_; j++) {
            covar_(j, i) = temp_covar[cur_base + id2[j]];
        }
    }

    if (covar_flag_) {
        LOGGER << "  loading " << head.covar_vec_cols_ << " covariates..." << std::endl;
        covariate_pseudo_inverse_.resize(head.covar_vec_cols_, num_indi_);
        if (fread(temp_covar, sizeof(double), num_covar_elements, ibin) != num_covar_elements) {
            LOGGER.e(0, "failed to read covariates from the saved model.");
        }
        for (uint64_t i = 0; i < num_indi_; i++) {
            uint64_t cur_base = id2[i] * head.covar_vec_cols_;
            for (uint64_t j = 0; j < head.covar_vec_cols_; j++) {
                covariate_pseudo_inverse_(j, i) = temp_covar[cur_base + j];
            }
        }
    }
    delete[] temp_covar;

    // read the environment variable
    if (has_envir_) {
        LOGGER << "  loading the environment variable..." << std::endl;
        double* envir_e;
        auto* temp_e = new double[num_indi_];
        envir_vec_scaled_.resize(num_indi_);
        envir_e = envir_vec_scaled_.data();
        fseek(ibin, head.envir_vec_start_, SEEK_SET);
        if (fread(temp_e, sizeof(double), num_indi_, ibin) != num_indi_) {
            LOGGER.e(0, "failed to read the environment variable from the saved model.");
        }
        // switch order;
        for (std::size_t i = 0; i < num_indi_; i++) {
            envir_e[i] = temp_e[id2[i]];
        }
        delete[] temp_e;
    }

    if (fam_flag_ && (!b_grammar_)) {
        LOGGER << "  loading V matrix..." << std::endl;
        std::vector<size_t> lookup = argsort(id2);

        std::vector<uint32_t> vi, vj;
        std::vector<double> val;
        vi.resize(head.inverse_variance_items_);
        vj.resize(head.inverse_variance_items_);
        val.resize(head.inverse_variance_items_);

        inverse_variance_.resize(num_indi_, num_indi_);

        uint32_t cur_item = 0;
        InvItem item;
        while (cur_item < head.inverse_variance_items_) {
            if (fread(&item, sizeof(item), 1, ibin) == 1) {
                vi[cur_item] = lookup[item.row_];
                vj[cur_item] = lookup[item.col_];
                val[cur_item] = item.val_;

                cur_item++;
            } else {
                LOGGER.e(0, "failed to read the V inverse from the saved model.");
            }
        }
        // reorder
        std::vector<size_t> ord_index = argsort(vj, vi);
        for (std::size_t i = 0; i < head.inverse_variance_items_; i++) {
            uint32_t idx = ord_index[i];
            inverse_variance_.insert(vi[idx], vj[idx]) = val[idx];
        }
    }

    inverse_variance_.finalize();
    inverse_variance_.makeCompressed();
    fclose(ibin);
    LOGGER << "  loaded successfully." << std::endl;
}

FastFAM::FastFAM() : FastFAM(legacy_options()) {
}

FastFAM::FastFAM(const Options& options) {
    // Registration diagnostics for the direct path, in the legacy registration
    // order; the adapter performs the same checks on the raw flags. Arity
    // checks on the raw option map stay adapter-only.
    if (options.mode_ == Mode::Grammar && options.grm_sparse_prefix_.empty()) {
        LOGGER.e(0, "--fastGWA-mlm only works with --grm-sparse.");
    }
    if (options.mode_ == Mode::Binary && options.grm_sparse_prefix_.empty()) {
        LOGGER.e(0, "--fastGWA-mlm-binary only works with --grm-sparse.");
    }
    if (options.save_residual_ && options.mode_ != Mode::Grammar) {
        LOGGER.e(0, "--save-fastGWA-mlm-residual can only work with --fastGWA-mlm.");
    }
    if (options.mode_ == Mode::Exact && options.grm_sparse_prefix_.empty()) {
        LOGGER.e(0, "--fastGWA-mlm-exact only works with --grm-sparse.");
    }
    if (options.mode_ == Mode::LR && !options.grm_sparse_prefix_.empty()) {
        LOGGER.e(0, "--fastGWA-lr is incompatible with --grm-sparse.");
    }

    // Instance view of the typed options under the legacy keys. Doubles are
    // copied straight through; no value is ever reformatted.
    options_["out"] = options.out_prefix_;
    options_["model_file"] = options.load_model_prefix_;
    options_["inv_method"] = options.inverse_method_;
    options_["VgEstMethod"] = options.vg_estimator_;
    // no-constrain always on, matching the legacy default.
    options_["no_constrain"] = "yes";
    options_["rel_only"] = options.rel_only_ ? "yes" : "no";
    if (options.mode_ == Mode::Grammar) {
        options_["grammar"] = "true";
    }
    if (options.mode_ == Mode::Binary) {
        options_["binary"] = "true";
    }
    if (!options.grm_sparse_prefix_.empty()) {
        options_["grmsparse_file"] = options.grm_sparse_prefix_;
    }
    if (options.save_residual_) {
        options_["save_resi"] = "true";
    }
    if (options.save_inverse_) {
        options_["save_inv"] = "yes";
    }
    if (options.save_binary_) {
        options_["save_bin"] = "yes";
    }
    if (options.no_filter_) {
        options_["no_filter"] = "yes";
    }
    if (options.c_inf_) {
        options_["c-inf"] = "yes";
    }
    if (options.c_inf_no_filter_) {
        options_["c-inf-no-filter"] = "yes";
    }
    if (!options.load_inv_prefix_.empty()) {
        options_["inv_file"] = options.load_inv_prefix_;
    }
    if (options.model_only_) {
        options_["model_only"] = "yes";
    }
    if (options.burden_test_) {
        options_["regiontest"] = "burden";
    }
    if (!options.set_list_.empty()) {
        options_["geneset"] = options.set_list_;
    }
    if (options.save_pheno_) {
        options_["save_pheno"] = "yes";
    }
    if (options.joint_covar_) {
        options_["adj_covar"] = "yes";
    }
    if (options.force_gwa_) {
        options_["force_gwa"] = "yes";
    }
    if (options.reml_detail_) {
        options_["reml_detail"] = "yes";
    }
    if (options.optimal_rho_) {
        options_["optimal-rho"] = "yes";
    }
    if (options.envir_) {
        options_["envir"] = "yes";
    }
    if (options.no_sandwich_) {
        options_["noSandwich"] = "yes";
    }
    options_d_["h2_limit"] = options.h2_limit_;
    options_d_["seed"] = options.seed_;
    options_d_["cv_threshold"] = options.cv_threshold_;
    options_d_["tao_start"] = options.tao_start_;
    options_d_["grid_size"] = options.grid_size_;

    // Saved-model flavor detection, matching the legacy registration behavior:
    // a .mdl.bin2 model is a saved GLMM (binary) model, a .mdl.bin model keeps
    // the default path, anything else is an error.
    if (!options.load_model_prefix_.empty()) {
        if (!check_file_readable(options.load_model_prefix_ + ".mdl.id")) {
            LOGGER.e(0, "can't read " + options.load_model_prefix_ + ".mdl.id.");
        }
        if (options_.find("binary") == options_.end()) {
            if (!check_file_readable(options.load_model_prefix_ + ".mdl.bin")) {
                if (check_file_readable(options.load_model_prefix_ + ".mdl.bin2")) {
                    options_["binary"] = "yes";
                } else {
                    LOGGER.e(0, "can't read the model binary file.");
                }
            }
        }
    }

    if (options.model_only_ && !options.load_model_prefix_.empty()) {
        LOGGER.e(0, "can't generate and load model at the same time.");
    }
    if (!options.set_list_.empty() && !check_file_readable(options.set_list_)) {
        LOGGER.e(0, "can't read " + options.set_list_);
    }
    if (options.burden_test_ && options.set_list_.empty()) {
        LOGGER.e(0, "set based test requires to load the set list by the --set-list flag.");
    }

    pheno_ = new Pheno(options.pheno_input_);
    marker_ = new Marker(options.marker_input_);
    this->geno_ = new Geno(pheno_, marker_, options.geno_input_);
    has_info_ = geno_->get_geno_has_info();

    num_indi_ = pheno_->count_keep();

    if (options_.find("binary") != options_.end()) {
        b_binary_ = true;
    }

    if (options_["model_file"] != "") {
        if (b_binary_) {
            load_bin_model();
        } else {
            load_model();
        }
        return;
    }

    if (options_.find("grammar") != options_.end()) {
        b_grammar_ = true;
    }

    if (options_d_["seed"] == 0) {
        seed_ = pheno_->get_seed();
    } else {
        seed_ = options_d_["seed"];
        LOGGER << "Using random seed: " << seed_ << std::endl;
    }

    double variance_genetic;
    double variance_residual;
    bool flag_est_ge = true;
    if (options.has_fixed_ge_) {
        variance_genetic = options.fixed_genetic_variance_;
        variance_residual = options.fixed_residual_variance_;
        flag_est_ge = false;
    }

    std::vector<std::string> ids;
    pheno_->get_pheno(ids, phenos_);
    if (ids.size() != num_indi_) {
        LOGGER.e(0, "Did you forget to specify --pheno?");
    }

    // read covar
    std::vector<uint32_t> remain_index, remain_index_covar;
    bool has_covar = false;
    Covar covariate_source(options.covar_input_);
    if (covariate_source.get_common_sample_index(ids, remain_index, remain_index_covar)) {
        has_covar = true;
        LOGGER.i(0, std::to_string(remain_index.size()) + " overlapping individuals with non-missing data to be included from the covariate file(s).");
        if (covariate_source.has_envir()) {
            has_envir_ = true;
        } else {
            has_envir_ = false;
        }
    } else {
        // have covariates, no overlapped
        if (covariate_source.has_covar()) {
            LOGGER.e(0, "no overlapping individual with non-missing data to be included from the covariate file(s).");
        } else {
            // no covariates
            remain_index.resize(ids.size());
            std::iota(remain_index.begin(), remain_index.end(), 0);
        }
    }

    std::vector<std::string> remain_ids(remain_index.size());
    std::transform(remain_index.begin(), remain_index.end(), remain_ids.begin(), [&ids](size_t pos) { return ids[pos]; });

    // read fam
    std::string ffam_file = "";
    fam_flag_ = true;
    if (options_.find("grmsparse_file") != options_.end()) {
        ffam_file = options_["grmsparse_file"];
    } else {
        fam_flag_ = false;
    }

    // index in ids when merge to spare fam
    std::vector<uint32_t> remain_index_fam;
    SpMat fam;

    if (fam_flag_) {
        read_sparse_grm(ffam_file, fam, remain_ids, remain_index_fam);
    } else {
        remain_index_fam.resize(remain_ids.size());
        std::iota(remain_index_fam.begin(), remain_index_fam.end(), 0);
    }

    int n_remain_index_fam = remain_index_fam.size();

    // reorder phenotype, covar
    std::vector<double> remain_phenos(n_remain_index_fam);
    std::vector<std::string> remain_ids_fam(n_remain_index_fam);
    std::vector<uint32_t> total_remain_index(n_remain_index_fam);
    for (int i = 0; i != n_remain_index_fam; i++) {
        uint32_t source_index = remain_index[remain_index_fam[i]];
        remain_phenos[i] = phenos_[source_index];
        remain_ids_fam[i] = ids[source_index];
        total_remain_index[i] = source_index;
    }
    // fix pheno keep
    pheno_->filter_keep_index(total_remain_index);
    num_indi_ = pheno_->count_keep();
    LOGGER.i(0, "After matching all the files, " + std::to_string(remain_phenos.size()) + " individuals to be included in the analysis.");

    // standerdize the phenotype, and condition the covar
    pheno_vec_ = Eigen::Map<Eigen::VectorXd>(remain_phenos.data(), remain_phenos.size());
    raw_pheno_vec_ = pheno_vec_;

    // condition the covar
    if (has_covar) {
        std::vector<double> remain_covar;
        std::vector<uint32_t> remain_inds_index;
        covariate_source.get_covar_x(remain_ids_fam, remain_covar, remain_inds_index);

        // get rid of duplicates
        int num_remain = remain_phenos.size();
        int num_remain_col = remain_covar.size() / num_remain;
        std::vector<int> remain_cols;
        for (int i = 0; i < num_remain_col; i++) {
            int base_index = i * num_remain;
            double first_value = remain_covar[base_index];
            int num_ident = 0;
            for (int j = 0; j < num_remain; j++) {
                if (std::abs(first_value - remain_covar[j + base_index]) < 1e-8) {
                    num_ident++;
                }
            }
            if (num_ident != num_remain) {
                remain_cols.push_back(i);
            }
        }

        int num_remain_col2 = remain_cols.size();
        if (num_remain_col2 != num_remain_col) {
            std::vector<double> remain_covar2;
            remain_covar2.reserve(num_remain_col2 * num_remain);
            LOGGER.w(0, "" + std::to_string(num_remain_col - num_remain_col2) + " duplicated covariates are removed.");
            for (int i = 0; i < num_remain_col2; i++) {
                int index2 = remain_cols[i] * num_remain;
                for (int j = 0; j < num_remain; j++) {
                    remain_covar2.push_back(remain_covar[index2 + j]);
                }
            }
            remain_covar = remain_covar2;
        }

        remain_covar.resize(remain_covar.size() + num_remain);
        std::fill(remain_covar.end() - num_remain, remain_covar.end(), 1.0);

        Eigen::MatrixXd concovar = Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>>(remain_covar.data(), num_remain, remain_covar.size() / num_remain);

        covar_flag_ = true;
        make_ih(concovar);
        if (!b_binary_) condition_covar_reg(pheno_vec_);
        if (options_.find("save_pheno") != options_.end()) {
            std::ofstream pheno_w((options_["out"] + ".cphen").c_str());
            if (!pheno_w) LOGGER.e(0, "failed to write " + options_["out"] + ".cphen");
            for (std::size_t k = 0; k < remain_ids_fam.size(); k++) {
                pheno_w << remain_ids_fam[k] << "\t" << pheno_vec_[k] << std::endl;
            }
            pheno_w.close();
        }

    } else {
        this->covar_.resize(pheno_vec_.size(), 1);
        this->covar_.setZero();
        this->covar_ = this->covar_.array() + 1;
    }

    // scale the envir to mean 0 and variance 1
    if (has_envir_) {
        std::vector<double> remain_envir;
        std::vector<uint32_t> remain_inds_index_2;
        covariate_source.get_envir_x(remain_ids_fam, remain_envir, remain_inds_index_2);
        envir_vec_ = Eigen::Map<Eigen::VectorXd>(remain_envir.data(), remain_envir.size());
        Eigen::VectorXd envir_vec_centered = envir_vec_ - Eigen::VectorXd::Ones(envir_vec_.size()) * (envir_vec_.mean());
        double envir_vec_sd = sqrt(envir_vec_centered.dot(envir_vec_centered) / (envir_vec_centered.size() - 1));
        envir_vec_scaled_ = envir_vec_centered / envir_vec_sd;
    }

    // joint covar
    if (options_.find("adj_covar") != options_.end() && covar_flag_) {
        b_precise_covar_ = true;
        LOGGER.i(0, "Fitting covariates jointly in the association analysis.");
        covar_flag_ = true;
    } else if (b_binary_) {
        covar_flag_ = true;
    } else {
        covar_flag_ = false;
        // not usefull now but useful to REML
        this->covar_.resize(pheno_vec_.size(), 1);
        this->covar_.setZero();
        this->covar_ = this->covar_.array() + 1;
    }

    if (b_binary_) {
        init_binary(fam);
        return;
    }

    // Center
    double pheno_vec_mean = pheno_vec_.mean();
    pheno_vec_ -= Eigen::VectorXd::Ones(pheno_vec_.size()) * pheno_vec_mean;

    double raw_mean = raw_pheno_vec_.mean();
    raw_pheno_vec_ = raw_pheno_vec_.array() - raw_mean;

    double variance_phenotypic = pheno_vec_.array().square().sum() / (pheno_vec_.size() - 1);
    if (variance_phenotypic < 1e-5) {
        LOGGER.e(0, "the Vp is below 1e-5. Please check: 1. Is there a scaling issue with the phenotype? 2. Can the covariates explain all the Vp (e.g., phenotype is included as a covariate by accident)? 3. If it is a binary trait, is the prevalence very low?");
    }

    std::map<std::string, std::string> mtd_string;
    mtd_string["REML"] = "fastGWA-REML (grid search)";
    mtd_string["HE"] = "Haseman-Elston regression";

    if (fam_flag_) {

        if (options_.find("inv_file") == options_.end()) {
            // no saved inv file
            std::vector<double> relatedness_values;
            std::vector<double> phenotype_products;

            if (flag_est_ge) {

                double optimal_rho; // optimal hyperparameter

                if (has_envir_) {

                    double grid_size = options_d_["grid_size"];

                    LOGGER.i(0, "Estimating the genetic variance (Vg) by grid search and " + mtd_string[options_["VgEstMethod"]] + "...");
                    LOGGER.ts("HE");

                    LOGGER.i(0, "Hyperparameter for grid search ranges from 0 to 1.");

                    SpMat envir_scaled_diag(envir_vec_scaled_.size(), envir_vec_scaled_.size());
                    envir_scaled_diag = envir_vec_scaled_.asDiagonal();
                    SpMat fam_temp;

                    std::vector<double> rho(grid_size); // Hyperparameter for grid search
                    std::vector<double> variance_genetic_grid(grid_size);
                    bool fam_flag_temp;
                    std::vector<double> fam_flag_vec(grid_size);
                    std::vector<double> pvalue_temp(grid_size);
                    std::vector<double> log_likelihood_temp(grid_size);

                    int optimal_iter;

                    if (options_["rel_only"] == "yes") { // to check the validity of using this method in G+G*E 2df test

                        for (int iteration = 0; iteration < grid_size; iteration++) {
                            rho[iteration] = iteration / (grid_size - 1.0);

                            std::cout << std::endl;
                            LOGGER.i(0, "When hyperparameter = " + std::to_string(rho[iteration]) + ",");

                            fam_flag_temp = fam_flag_;
                            fam_temp = rho[iteration] * fam + (1 - rho[iteration]) * envir_scaled_diag * fam * envir_scaled_diag;

                            LOGGER.i(0, "Use related pairs only.");
                            for (int k = 0; k < fam_temp.outerSize(); ++k) {
                                for (SpMat::InnerIterator it(fam_temp, k); it; ++it) {
                                    if (it.row() < it.col()) {
                                        relatedness_values.push_back(it.value());
                                        phenotype_products.push_back(pheno_vec_[it.row()] * pheno_vec_[it.col()]);
                                    }
                                }
                            }

                            variance_genetic_grid[iteration] = he::regress(phenotype_products, relatedness_values, fam_flag_temp, pvalue_temp[iteration]);
                            fam_flag_vec[iteration] = fam_flag_temp;

                            relatedness_values.clear();
                            phenotype_products.clear();
                        }

                        std::cout << std::endl;
                        for (int iteration = 0; iteration < grid_size; iteration++) {
                            LOGGER.i(0, "Hyperparameter = " + std::to_string(rho[iteration]) + ", " + "Vg = " + std::to_string(variance_genetic_grid[iteration]) + ", " + "P = " + std::to_string(pvalue_temp[iteration]));
                        }
                        std::cout << std::endl;

                        optimal_iter = std::min_element(pvalue_temp.begin(), pvalue_temp.end()) - pvalue_temp.begin();
                        optimal_rho = rho[optimal_iter];
                        LOGGER.i(0, "The hyperparameter with the smallest p value is the optimal hyperparameter.");

                    } else {

                        for (int iteration = 0; iteration < grid_size; iteration++) {
                            rho[iteration] = iteration / (grid_size - 1.0);

                            std::cout << std::endl;
                            LOGGER.i(0, "When hyperparameter = " + std::to_string(rho[iteration]) + ",");

                            fam_flag_temp = fam_flag_;
                            fam_temp = rho[iteration] * fam + (1 - rho[iteration]) * envir_scaled_diag * fam * envir_scaled_diag;

                            std::string vg_est_method = options_["VgEstMethod"];
                            if (vg_est_method == "HE") {
                                variance_genetic_grid[iteration] = he::regress(fam_temp, pheno_vec_, fam_flag_temp, pvalue_temp[iteration]);
                                fam_flag_vec[iteration] = fam_flag_temp;

                            } else if (vg_est_method == "MCREML") {
                                // for now, the mcreml will not be adopted for estimating variance components in the G+G*E 2df test
                                LOGGER.e(0, "Unknown method to estimate the Vg");
                            } else if (vg_est_method == "REML") {
                                variance_genetic_grid[iteration] = sp_reml_2df(fam_temp, pheno_vec_, fam_flag_temp, rho[iteration], log_likelihood_temp[iteration]);
                                fam_flag_vec[iteration] = fam_flag_temp;
                            } else {
                                LOGGER.e(0, "Unknown method to estimate the Vg");
                            }
                        }

                        std::string vg_est_method = options_["VgEstMethod"];
                        if (vg_est_method == "HE") {
                            std::cout << std::endl;
                            for (int iteration = 0; iteration < grid_size; iteration++) {
                                LOGGER.i(0, "Hyperparameter = " + std::to_string(rho[iteration]) + ", " + "Vg = " + std::to_string(variance_genetic_grid[iteration]) + ", " + "P = " + std::to_string(pvalue_temp[iteration]));
                            }
                            std::cout << std::endl;

                            optimal_iter = std::min_element(pvalue_temp.begin(), pvalue_temp.end()) - pvalue_temp.begin();
                            optimal_rho = rho[optimal_iter];
                            LOGGER.i(0, "The hyperparameter with the smallest p value is the optimal hyperparameter.");
                        } else if (vg_est_method == "REML") {
                            std::cout << std::endl;
                            for (int iteration = 0; iteration < grid_size; iteration++) {
                                LOGGER.i(0, "Hyperparameter = " + std::to_string(rho[iteration]) + ", " + "Vg = " + std::to_string(variance_genetic_grid[iteration]) + ", " + "logL = " + std::to_string(log_likelihood_temp[iteration]));
                            }
                            std::cout << std::endl;

                            optimal_iter = std::max_element(log_likelihood_temp.begin(), log_likelihood_temp.end()) - log_likelihood_temp.begin();
                            optimal_rho = rho[optimal_iter];
                            LOGGER.i(0, "The hyperparameter with the largest log likelihood is the optimal hyperparameter.");
                        }
                    }

                    // update fam_flag , fam , variance_genetic
                    LOGGER.i(0, "The optimal hyperparameter is " + std::to_string(optimal_rho));
                    fam_flag_ = fam_flag_vec[optimal_iter];
                    fam = optimal_rho * fam + (1 - optimal_rho) * envir_scaled_diag * fam * envir_scaled_diag;
                    variance_genetic = variance_genetic_grid[optimal_iter];
                    LOGGER.i(0, "The optimal Vg is " + std::to_string(variance_genetic));

                    std::ofstream o_optimal_rho;
                    if (options_.find("optimal-rho") != options_.end()) {
                        o_optimal_rho.open(options_["out"] + ".optimalrho");
                        o_optimal_rho << optimal_rho << std::endl;
                        o_optimal_rho.close();
                    }
                } else {
                    LOGGER.i(0, "Estimating the genetic variance (Vg) by " + mtd_string[options_["VgEstMethod"]] + "...");
                    LOGGER.ts("HE");
                    if (options_["rel_only"] == "yes") {
                        LOGGER.i(0, "Using related pairs only.");
                        for (int k = 0; k < fam.outerSize(); ++k) {
                            for (SpMat::InnerIterator it(fam, k); it; ++it) {
                                if (it.row() < it.col()) {
                                    relatedness_values.push_back(it.value());
                                    phenotype_products.push_back(pheno_vec_[it.row()] * pheno_vec_[it.col()]);
                                }
                            }
                        }

                        variance_genetic = he::regress(phenotype_products, relatedness_values, fam_flag_);
                    } else {
                        std::string vg_est_method = options_["VgEstMethod"];
                        if (vg_est_method == "HE") {
                            variance_genetic = he::regress(fam, pheno_vec_, fam_flag_);
                        } else if (vg_est_method == "MCREML") {
                            variance_genetic = mcreml(fam, pheno_vec_, fam_flag_);
                        } else if (vg_est_method == "REML") {
                            variance_genetic = sp_reml(fam, pheno_vec_, fam_flag_);
                        } else {
                            LOGGER.e(0, "Unknown method to estimate the Vg");
                        }
                    }
                }
                if (options_.find("force_gwa") != options_.end()) {
                    if (!fam_flag_) {
                        LOGGER.w(0, " Forcing the program to run fastGWA MLM");
                    }
                    fam_flag_ = true;
                }

                if (fam_flag_) {
                    variance_residual = variance_phenotypic - variance_genetic;
                    if (variance_genetic < 0 && options_.find("force_gwa") == options_.end()) {
                        LOGGER.w(0, "Constraining Vg to 0.");
                        fam_flag_ = false;
                    } else if (variance_genetic > variance_phenotypic && fam_flag_) {
                        if (options_.find("no_constrain") != options_.end()) {
                            LOGGER.w(0, "Vg is larger than Vp");
                        } else {
                            variance_genetic = 0.99 * variance_phenotypic;
                            LOGGER.w(0, "Constraining Vg to 0.99 * Vp: " + std::to_string(variance_genetic) + ".");
                        }
                    }
                }
                if (options_["VgEstMethod"] == "REML") {
                    LOGGER << "fastGWA-REML runtime: ";
                } else if (options_["VgEstMethod"] == "HE") {
                    LOGGER << "HE regression runtime: ";
                }
                LOGGER << LOGGER.tp("HE") << " sec." << std::endl;
            }
            if (!fam_flag_) {
                LOGGER.w(0, "the estimate of Vg is not statistically significant (i.e., p > 0.05). "
                            "This is likely because the number of closely related individuals in the sample is not large enough. "
                            "\nIn this case, the program will use linear regression for association test.");

                fam.resize(0, 0);
                inverse_variance_.resize(0, 0);
                if (options_.find("save_inv") != options_.end()) {
                    std::ofstream inv_id((options_["out"] + ".grm.id").c_str());
                    if (!inv_id) LOGGER.e(0, "failed to write to " + options_["out"] + ".grm.id");
                    inv_id << "--fastGWA" << std::endl;
                    inv_id.close();
                }
                goto save_res;
            }

            if (!b_grammar_) {
                // ordinary inverse way.
                inverse_fam(fam, variance_genetic, variance_residual);
                if (options_.find("save_inv") != options_.end()) {
                    LOGGER.i(0, "Saving the inverse of V matrix for further analysis, to be used by --load-inv for further analysis");
                    std::ofstream inv_id((options_["out"] + ".grm.id").c_str());
                    if (!inv_id) LOGGER.e(0, "failed to write to " + options_["out"] + ".grm.id");
                    for (const std::string& id : remain_ids_fam) {
                        inv_id << id << std::endl;
                    }

                    FILE* inv_out = fopen((options_["out"] + ".grm.inv").c_str(), "wb");
                    if (inv_out == nullptr) {
                        LOGGER.e(0, "failed to write to [" + options_["out"] + ".grm.inv]");
                    }
                    InvItem item;
                    for (int k = 0; k < inverse_variance_.outerSize(); ++k) {
                        for (SpMat::InnerIterator it(inverse_variance_, k); it; ++it) {
                            item.row_ = it.row();
                            item.col_ = it.col();
                            item.val_ = it.value();
                            if (fwrite(&item, sizeof(item), 1, inv_out) != 1) {
                                LOGGER.e(0, "failed to write to [" + options_["out"] + ".grm.inv]");
                            }
                        }
                    }
                    fclose(inv_out);

                    LOGGER.i(0, "The inverse of V matrix has been saved to [" + options_["out"] + ".grm.inv]");
                }
            } else {
                if (has_envir_) {
                    SpMat eye(fam.rows(), fam.cols());
                    eye.setIdentity();
                    fam *= variance_genetic;
                    fam += eye * variance_residual;
                    LOGGER.ts("tuning");
                    solver_.compute(fam);
                    if (solver_.info() != Eigen::Success) {
                        LOGGER.e(0, "the V matrix is not invertible.");
                    }
                    inverse_variance_phenotype_ = solver_.solve(pheno_vec_);
                } else {
                    // grammar approx.
                    grammar(fam, variance_genetic, variance_residual);
                }
            }
        } else {
            // use saved inv
            std::string id_file = options_["inv_file"] + ".grm.id";
            std::ifstream h_id(id_file.c_str());
            if (!h_id) {
                LOGGER.e(0, "can't read file [" + id_file + "].");
            }
            std::string line;
            uint32_t cur_index = 0;
            std::getline(h_id, line);
            if (line == "--fastGWA") {
                fam_flag_ = false;
                LOGGER.w(0, "The estimate of Vg is not statistically significant (i.e., p > 0.05). "
                            "This is likely because the number of relatives is not large enough. "
                            "\nPerforming simple regression via removing --grm-sparse instead...");

                fam.resize(0, 0);
                inverse_variance_.resize(0, 0);
                return;
            }
            // go to the original position
            h_id.clear();
            h_id.seekg(0);
            while (std::getline(h_id, line)) {
                if (line != remain_ids_fam[cur_index]) {
                    LOGGER.e(0, "sample IDs are not same from line " + std::to_string(cur_index + 1) + " in [" + id_file + "].");
                }
                cur_index++;
            }
            h_id.close();
            if (cur_index == remain_ids_fam.size()) {
                LOGGER.i(0, std::to_string(cur_index) + " samples are confirmed to be identical in V inverse [" + id_file + "].");
            } else {
                LOGGER.e(0, "the file is empty or lines are not consistent in inverse V [" + id_file + "].");
            }

            inverse_variance_.resize(pheno_vec_.size(), pheno_vec_.size());
            std::string in_name = options_["inv_file"] + ".grm.inv";
            LOGGER.i(0, "Loading the inverse of V martrix from " + in_name + "...");
            LOGGER.ts("LOAD_INV");
            FILE* in_file = fopen(in_name.c_str(), "rb");
            if (!in_file) {
                LOGGER.e(0, "can't open the file.");
            }
            fseek(in_file, 0L, SEEK_END);
            size_t file_size = ftell(in_file);
            rewind(in_file);

            InvItem item;
            size_t cur_pos = 0;
            while (cur_pos < file_size) {
                if (fread(&item, sizeof(item), 1, in_file) == 1) {
                    inverse_variance_.insert(item.row_, item.col_) = item.val_;
                    cur_pos += sizeof(item);
                } else {
                    LOGGER.e(0, "can't read file in pos: " + std::to_string(cur_pos));
                }
            }
            fclose(in_file);

            inverse_variance_.finalize();
            inverse_variance_.makeCompressed();
            LOGGER.i(0, "Inverse of V matrix loaded in " + std::to_string(LOGGER.tp("LOAD_INV")) + " seconds.");
        }
    }

    variance_residual_saved_ = variance_residual;

save_res:
    if (options_.find("model_only") != options_.end()) {
        LOGGER << "Saving fastGWA model information..." << std::endl;
        std::string id_file = options_["out"] + ".mdl.id";
        std::ofstream inv_id(id_file.c_str());
        if (!inv_id) LOGGER.e(0, "failed to write " + options_["out"] + ".grm.id");
        std::vector<std::string> model_ids = pheno_->get_id(0, num_indi_ - 1, "\t");
        for (auto& t_id : model_ids) {
            inv_id << t_id << "\n";
        }
        inv_id.close();
        LOGGER << "Sample information has been saved to [" << id_file << "]." << std::endl;

        MDLHeader header;
        header.magic_[0] = 'f';
        header.magic_[1] = 'G';
        header.magic_[2] = 'W';
        header.magic_[3] = 'A';
        header.magic_[4] = '\0';
        header.num_indi_ = num_indi_;
        header.fam_flag_ = fam_flag_;
        header.is_grammar_ = b_grammar_;
        header.pheno_vec_start_ = 512;
        header.covar_flag_ = covar_flag_;
        header.covar_vec_start_ = header.pheno_vec_start_ + header.num_indi_ * 8;
        header.covar_vec_cols_ = this->covar_.cols();
        uint64_t covar_size = header.covar_vec_cols_ * header.num_indi_ * 8;
        header.has_envir_ = has_envir_;
        header.envir_vec_start_ = header.covar_vec_start_ + covar_size + (header.covar_flag_ ? covar_size : 0);
        header.inverse_variance_start_ = header.envir_vec_start_ + (header.has_envir_ ? header.num_indi_ * 8 : 0);
        if (header.fam_flag_ & (!header.is_grammar_)) header.inverse_variance_items_ = inverse_variance_.nonZeros();
        header.grammar_gamma_ = grammar_gamma_;
        header.variance_residual_saved_ = variance_residual_saved_;

        std::string bin_file = options_["out"] + ".mdl.bin";
        FILE* obin = fopen(bin_file.c_str(), "wb");
        if (!obin) {
            LOGGER.e(0, "can't open " + bin_file + " to write.");
        }

        if (fwrite(&header, sizeof(header), 1, obin) != 1) {
            LOGGER.e(0, "can't write headers to " + bin_file + ".");
        }

        fseek(obin, header.pheno_vec_start_, SEEK_SET);
        if (header.has_envir_) {
            if (fwrite(inverse_variance_phenotype_.data(), sizeof(double), header.num_indi_, obin) != header.num_indi_) {
                LOGGER.e(0, "can't write phenotype data to " + bin_file + ".");
            }
        } else if (fam_flag_ && header.is_grammar_) {
            if (fwrite(inverse_variance_phenotype_scaled_.data(), sizeof(double), header.num_indi_, obin) != header.num_indi_) {
                LOGGER.e(0, "can't write phenotype data to " + bin_file + ".");
            }
        } else {
            if (fwrite(this->pheno_vec_.data(), sizeof(double), header.num_indi_, obin) != header.num_indi_) {
                LOGGER.e(0, "can't write phenotype data to " + bin_file + ".");
            }
        }

        uint64_t num_covar_elements = (uint64_t)header.num_indi_ * header.covar_vec_cols_;
        fseek(obin, header.covar_vec_start_, SEEK_SET);
        if (fwrite(this->covar_.data(), sizeof(double), num_covar_elements, obin) != num_covar_elements) {
            LOGGER.e(0, "can't write covariates to " + bin_file + ".");
        }

        if (header.covar_flag_) {
            if (fwrite(this->covariate_pseudo_inverse_.data(), sizeof(double), num_covar_elements, obin) != num_covar_elements) {
                LOGGER.e(0, "can't write covariates to " + bin_file + ".");
            }
        }

        fseek(obin, header.envir_vec_start_, SEEK_SET);
        if (header.has_envir_) {
            if (fwrite(envir_vec_scaled_.data(), sizeof(double), header.num_indi_, obin) != header.num_indi_) {
                LOGGER.e(0, "can't write phenotype data to " + bin_file + ".");
            }
        }

        fseek(obin, header.inverse_variance_start_, SEEK_SET);
        if (header.fam_flag_ && (!header.is_grammar_)) {
            InvItem item;
            for (int k = 0; k < inverse_variance_.outerSize(); ++k) {
                for (SpMat::InnerIterator it(inverse_variance_, k); it; ++it) {
                    item.row_ = it.row();
                    item.col_ = it.col();
                    item.val_ = it.value();
                    if (fwrite(&item, sizeof(item), 1, obin) != 1) {
                        LOGGER.e(0, "can't write V inverse to " + bin_file + ".");
                    }
                }
            }
        }
        fclose(obin);
        LOGGER << "Model has been saved to [" << bin_file << "]." << std::endl;
    }
}

FastFAM::~FastFAM() {
    delete pheno_;
    delete marker_;
    delete geno_;
}

void FastFAM::make_ih(Eigen::MatrixXd& covariate_matrix) {
    Eigen::MatrixXd ctc = covariate_matrix.transpose() * covariate_matrix;
    Eigen::FullPivLU<Eigen::MatrixXd> lu(ctc);
    if (lu.rank() < ctc.rows()) {
        LOGGER.w(0, "Highly correlated columns are found in the covariate matrix. The results are still reliable in most cases.");
    }
    covar_ = covariate_matrix;

    covariate_pseudo_inverse_ = lu.solve(covariate_matrix.transpose());
}

void FastFAM::condition_covar_bin_reg(Eigen::Ref<Eigen::VectorXd> adjusted_pheno) {
    auto* hy = new double[num_indi_];
    const char n_t = 'N';
    const double a1 = 1.0;
    const double a2 = -1.0;
    const double b1 = 0;
    const double b2 = 1.0;
    const int incr = 1;
#if GCTA_CPU_x86
    dgemv(&n_t, &num_covar_, &numi_indi_, &a1, covariate_pseudo_inverse_.data(), &num_covar_, adjusted_pheno.data(), &incr, &b1, hy, &incr);
    dgemv(&n_t, &numi_indi_, &num_covar_, &a2, covar_.data(), &numi_indi_, hy, &incr, &b2, adjusted_pheno.data(), &incr);
#else
    dgemv_(&n_t, &num_covar_, &numi_indi_, &a1, covariate_pseudo_inverse_.data(), &num_covar_, adjusted_pheno.data(), &incr, &b1, hy, &incr);
    dgemv_(&n_t, &numi_indi_, &num_covar_, &a2, covar_.data(), &numi_indi_, hy, &incr, &b2, adjusted_pheno.data(), &incr);
#endif
    delete[] hy;
}

void FastFAM::condition_covar_reg(Eigen::Ref<Eigen::VectorXd> adjusted_pheno) {

    if (covar_flag_) {
        adjusted_pheno = adjusted_pheno - covar_ * (covariate_pseudo_inverse_ * adjusted_pheno);
    }
}

void generate_random(Eigen::Ref<Eigen::MatrixXd> mat) {
    uint64_t row = mat.rows();
    uint64_t col = mat.cols();

    boost::mt19937 rng(std::chrono::system_clock::now().time_since_epoch().count() + 77);
    boost::variate_generator<boost::mt19937&, boost::normal_distribution<>>
        randn(rng, boost::normal_distribution<>(0.0, 1.0));
    for (std::size_t i = 0; i < col; i++) {
        for (std::size_t j = 0; j < row; j++) {
            mat(j, i) = randn();
        }
    }
}

void FastFAM::gen_rand_y(uint64_t* genobuf, int marker_count) {
    Eigen::MatrixXd genotype_matrix(num_indi_, marker_count);
    double* ptr = genotype_matrix.data();
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        geno_->make_marker_x(genobuf, i, ptr + i * num_indi_, true, true);
    }

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < mc_trails_; i++) {
        rand_y_.col(i) += genotype_matrix * rand_beta_.block(finished_rand_marker_, i, marker_count, 1);
    }

    finished_rand_marker_ += marker_count;
}

void FastFAM::est_beta(uint64_t* genobuf, int marker_count) {
    Eigen::MatrixXd genotype_matrix(num_indi_, marker_count);
    double* ptr = genotype_matrix.data();
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        geno_->make_marker_x(genobuf, i, ptr + i * num_indi_, true, true);
    }

    pheno_est_beta_.block(finished_rand_marker_, 0, marker_count, 1) = genotype_matrix.transpose() * reml_inverse_variance_phenotype_;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < mc_trails_; i++) {
        rand_est_beta_.block(finished_rand_marker_, i, marker_count, 1) = genotype_matrix.transpose() * random_inverse_variance_phenotype_.col(i);
    }

    finished_rand_marker_ += marker_count;
}
// mcreml
double FastFAM::fit_reml(double logdet, const SpMat& fam, const Eigen::VectorXd& pheno_values) {
    SpMat eye(fam.rows(), fam.cols());
    eye.setIdentity();

    uint32_t sample_count = fam.cols();
    double det = exp(logdet);
    double sqrt_det = sqrt(det);

    // solve the covariance matrix
    SpMat covariance_matrix = fam + det * eye;
    Eigen::SimplicialLDLT<SpMat> ldlt_solver;
    ldlt_solver.compute(covariance_matrix);
    if (ldlt_solver.info() != Eigen::Success) {
        LOGGER.e(0, "the V matrix is not invertible.");
    }

    std::vector<uint32_t> marker_index = marker_->get_extract_index();
    uint32_t marker_count = marker_index.size();

    finished_rand_marker_ = 0;
    std::vector<std::function<void(uint64_t*, int)>> call_backs;
    if (!geno_->filter_maf()) {
        call_backs.emplace_back(std::bind(&Geno::freq64, geno_, std::placeholders::_1, std::placeholders::_2));
    }
    call_backs.emplace_back(std::bind(&FastFAM::gen_rand_y, this, std::placeholders::_1, std::placeholders::_2));
    geno_->loop_64block(marker_index, call_backs, true);

    Eigen::VectorXd sum_e2_rand(mc_trails_); // sum e rand ^ 2
    double det2 = det * det;
    #pragma omp parallel for
    for (int i = 0; i < mc_trails_; i++) {
        rand_y_.col(i) = rand_y_.col(i) + sqrt_det * rand_e_.col(i);
        random_inverse_variance_phenotype_.col(i) = ldlt_solver.solve(rand_y_.col(i));
        sum_e2_rand(i) = det2 * (random_inverse_variance_phenotype_.col(i).squaredNorm());
    }

    LOGGER << "solve VinvY" << std::endl;
    reml_inverse_variance_phenotype_ = ldlt_solver.solve(pheno_values);
    double sum_e2 = det2 * (reml_inverse_variance_phenotype_.squaredNorm());

    finished_rand_marker_ = 0;
    std::vector<std::function<void(uint64_t*, int)>> call_backs2;
    if (!geno_->filter_maf()) {
        call_backs2.emplace_back(std::bind(&Geno::freq64, geno_, std::placeholders::_1, std::placeholders::_2));
    }
    call_backs2.emplace_back(std::bind(&FastFAM::est_beta, this, std::placeholders::_1, std::placeholders::_2));
    geno_->loop_64block(marker_index, call_backs2, true);

    LOGGER << "sum of betas" << std::endl;

    Eigen::VectorXd sum_beta2_rand(mc_trails_);
    double invm2 = 1.0 / marker_count / marker_count;
    #pragma omp parallel for
    for (int i = 0; i < mc_trails_; i++) {
        sum_beta2_rand(i) = invm2 * rand_est_beta_.col(i).squaredNorm();
    }

    // sum beta 2
    LOGGER << "Get the sum of betas" << std::endl;
    double sum_beta2 = invm2 * pheno_est_beta_.squaredNorm();

    double objective = log((sum_beta2 / sum_e2) / (sum_beta2_rand.sum() / sum_e2_rand.sum()));
    return objective;
}

double FastFAM::mcreml(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& is_sig) {
    uint64_t sample_count = pheno_values.size();
    uint64_t marker_count = marker_->get_extract_index().size();
    // get random vectors
    mc_trails_ = 4e9 / sample_count;
    mc_trails_ = mc_trails_ > 15 ? 15 : mc_trails_;
    mc_trails_ = mc_trails_ < 3 ? 3 : mc_trails_;

    rand_y_.resize(sample_count, mc_trails_);
    rand_y_.setZero();

    rand_beta_.resize(marker_count, mc_trails_);
    rand_e_.resize(sample_count, mc_trails_);
    generate_random(rand_beta_);
    rand_beta_ = rand_beta_.array() * sqrt(1.0 / marker_count);

    generate_random(rand_e_);

    random_inverse_variance_phenotype_.resize(sample_count, mc_trails_);
    reml_inverse_variance_phenotype_.resize(sample_count);

    pheno_est_beta_.resize(marker_count, mc_trails_);
    rand_est_beta_.resize(marker_count, mc_trails_);

    double hsq1 = 0.25;
    double logdet1 = log((1 - hsq1) / hsq1);
    LOGGER << "Fitting MCREML, logdet: " << logdet1 << " h2: " << hsq1 << std::endl;
    double f1 = fit_reml(logdet1, fam, pheno_values);

    double hsq2;
    if (f1 < 0) {
        hsq2 = 0.125;
    } else {
        hsq2 = 0.50;
    }
    double logdet2 = log((1 - hsq2) / hsq2);
    LOGGER << "Fitting MCREML, logdet: " << logdet2 << " h2: " << hsq2 << std::endl;
    double f2 = fit_reml(logdet2, fam, pheno_values);

    double prev2_logdet = logdet1, prev_logdet = logdet2;
    double prev2_f = f1, prev_f = f2;
    double objective, logdet;
    for (int i = 0; i < 5; i++) {
        logdet = (prev2_logdet * prev_f - prev_logdet * prev2_f) / (prev_f - prev2_f);
        if (std::abs(logdet - prev_logdet) < 0.01) {
            break;
        }
        LOGGER << "Fitting MCREML, logdet: " << logdet << std::endl;
        objective = fit_reml(logdet, fam, pheno_values);
        prev2_logdet = prev_logdet;
        prev_logdet = logdet;
        prev2_f = prev_f;
        prev_f = objective;
    }

    double h2 = pheno_values.dot(reml_inverse_variance_phenotype_) / sample_count;
    LOGGER << "  Vg = " << h2 << std::endl;
    is_sig = true;
    return h2;
}

void FastFAM::log_lreml(const Eigen::Ref<const Eigen::VectorXd> pheno_values, const std::vector<double>& varcomp, double& log_l, double* hinv) {
    int n_comp = varcomp.size();
    int sample_count = components_[0].cols();

    SpMat covariance_matrix(sample_count, sample_count);
    for (int j = 0; j < n_comp; j++) {
        covariance_matrix += varcomp[j] * components_[j];
    }

    Eigen::SimplicialLDLT<SpMat> v_ldlt_solver;
    v_ldlt_solver.compute(covariance_matrix);
    if (v_ldlt_solver.info() != Eigen::Success) {
        LOGGER.e(0, "the V matrix is not invertible.");
    }

    Eigen::VectorXd diagonal = v_ldlt_solver.vectorD();
    double logdet_v = diagonal.array().log().sum();

    Eigen::MatrixXd solved_covariates = v_ldlt_solver.solve(covar_); // n*c

    Eigen::MatrixXd xt_vi_x = covar_.transpose() * solved_covariates; // c*c
    INVmethod method = INVmethod::InvFqr;
    double logdet_xt_vi_x;
    int rank;
    if (!square_matrix_inverse(xt_vi_x, logdet_xt_vi_x, rank, method)) {
        LOGGER.e(0, "the XtViX matrix is not invertible.");
    }

    Eigen::MatrixXd b_proj_t = solved_covariates * xt_vi_x;   // n*c
    Eigen::VectorXd b2 = b_proj_t.transpose() * pheno_values; // c*1
    Eigen::VectorXd resi = pheno_values - covar_ * b2;        // n*1
    Eigen::VectorXd py = v_ldlt_solver.solve(resi);

    log_l = -0.5 * (logdet_v + logdet_xt_vi_x + pheno_values.dot(py));

    if (hinv) {
        Eigen::MatrixXd a_py(sample_count, n_comp);
        for (int i = 0; i < n_comp; i++) {
            a_py.col(i) = components_[i] * py;
        }

        Eigen::MatrixXd hi(n_comp, n_comp);
        for (int i = 0; i < n_comp; i++) {
            Eigen::VectorXd cur_a_py = a_py.col(i);
            Eigen::VectorXd cvec = v_ldlt_solver.solve(cur_a_py) - solved_covariates * (b_proj_t.transpose() * cur_a_py);
            hi(i, i) = 0.5 * cur_a_py.dot(cvec);
            for (int j = 0; j < i; j++) {
                hi(j, i) = 0.5 * a_py.col(j).dot(cvec);
                hi(i, j) = hi(j, i);
            }
        }
        INVmethod mtd_hi = INVmethod::InvFqr;
        double logdet_hi;
        int hi_rank;
        if (!square_matrix_inverse(hi, logdet_hi, hi_rank, mtd_hi)) {
            LOGGER.e(0, "the Hi matrix is not invertible.");
        }
        memcpy(hinv, hi.data(), n_comp * n_comp * sizeof(double));
    }
}

double FastFAM::sp_reml(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& is_sig) {
    int n_comp = 2;

    int sample_count = pheno_values.size();
    int n_covar = covar_.cols();

    components_.resize(2);
    components_[0] = fam;
    components_[1].resize(sample_count, sample_count);
    components_[1].setIdentity();

    double variance_phenotypic = pheno_values.array().square().sum() / (sample_count - 1);

    std::vector<int> trails = {101, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16};
    double max_variance_genetic = variance_phenotypic * options_d_["h2_limit"];
    double start = 0;
    double end = max_variance_genetic;
    double end_log_likelihood = 0;
    std::vector<bool> b_end_nan(trails.size());
    std::vector<double> starts(trails.size());
    std::vector<double> ends(trails.size());
    std::vector<double> steps(trails.size());

    bool b_reml = false;
    std::ofstream out;
    if (options_.find("reml_detail") != options_.end()) {
        b_reml = true;
        out.open(options_["out"] + ".reml");
        if (!out) {
            LOGGER.e(0, "failed to open the " + options_["out"] + ".reml");
        }

        out << std::setprecision(std::numeric_limits<double>::digits10);
        out << "index\tlogL\tVg\tVe" << std::endl;
    }

    for (std::size_t iter = 0; iter < trails.size(); iter++) {
        int n_trails = trails[iter];
        double step = (end - start) / (n_trails - 1);
        std::vector<double> varcomps(n_trails);
        std::vector<double> log_ls(n_trails);

        #pragma omp parallel for
        for (int i = 0; i < n_trails; i++) {
            std::vector<double> varcomp(n_comp);
            varcomp[0] = start + i * step;
            varcomp[1] = variance_phenotypic - varcomp[0];
            double log_l;
            log_lreml(pheno_values, varcomp, log_l);
            varcomps[i] = varcomp[0];
            log_ls[i] = log_l;
        }

        double max_log_likelihood = -1e300;
        double max_varcomp = 0;

        int max_index = 0;
        for (int i = 0; i < n_trails; i++) {
            double log_l = log_ls[i];
            if (log_l > max_log_likelihood) {
                max_log_likelihood = log_l;
                max_varcomp = varcomps[i];
                max_index = i;
            }
        }
        if (max_index == 0) {
            start = varcomps[max_index];
            end = varcomps[max_index + 1];
            end_log_likelihood = log_ls[max_index + 1];
        } else if (max_index == n_trails - 1) {
            start = varcomps[max_index - 1];
            end = varcomps[max_index];
            end_log_likelihood = log_ls[max_index];
        } else {
            start = varcomps[max_index - 1];
            end = varcomps[max_index + 1];
            end_log_likelihood = log_ls[max_index + 1];
        }

        if (b_reml) {
            for (std::size_t i = 0; i < log_ls.size(); i++) {
                out << i << "\t" << log_ls[i] << "\t" << varcomps[i] << "\t" << variance_phenotypic - varcomps[i] << std::endl;
            }
            out << "----------------------------" << std::endl;
        }

        if (!std::isfinite(end_log_likelihood)) {
            b_end_nan[iter] = true;
        } else {
            b_end_nan[iter] = false;
        }
        starts[iter] = start;
        ends[iter] = end;
        steps[iter] = step;

        LOGGER << "Iteration " << iter + 1 << ", step size: " << step << ", logL: " << max_log_likelihood
               << ". Vg: " << max_varcomp
               << ", searching range: " << start << " to " << end << std::endl;
    }

    if (b_reml) {
        out.close();
    }

    double variance_genetic = (start + end) / 2.0;
    double variance_residual = variance_phenotypic - variance_genetic;

    if (b_reml) {
        LOGGER << "\n"
               << "Upper boundary detail: " << std::endl;
        LOGGER << "  " << "iter\tstep\tstart\tend\tendNAN" << std::endl;
        LOGGER << std::boolalpha;
        for (std::size_t iter = 0; iter < trails.size(); iter++) {
            LOGGER << "  " << iter << "\t" << steps[iter] << "\t" << starts[iter] << "\t" << ends[iter] << "\t" << b_end_nan[iter] << std::endl;
        }
        LOGGER << std::endl;
    }

    if (b_end_nan[0] && variance_residual < 0) {
        std::streamsize ss = std::cout.precision();
        LOGGER << "Best guess Vg "
               << std::setprecision(std::numeric_limits<double>::digits10)
               << "range: " << start << " to " << end
               << ", Vp: " << variance_phenotypic << std::setprecision(ss) << std::endl;
        LOGGER.e(0, "fastGWA-REML can't converge.");
    }

    if (max_variance_genetic - end <= 1e-10) {
        std::streamsize ss = std::cout.precision();
        LOGGER << "Best guess Vg "
               << std::setprecision(std::numeric_limits<double>::digits10)
               << "range: " << start << " to " << end
               << ", Vp: " << variance_phenotypic << std::setprecision(ss) << std::endl;

        LOGGER.e(0, "fastGWA-REML can't converge – hit the upper limit!");
    }

    LOGGER << "fastGWA-REML converged." << std::endl;

    double log_l;
    Eigen::MatrixXd hinv(n_comp, n_comp);
    std::vector<double> varcomp(n_comp);
    varcomp[0] = variance_genetic;
    varcomp[1] = variance_residual;
    log_lreml(pheno_values, varcomp, log_l, hinv.data());

    LOGGER << "logL: " << log_l << std::endl;

    LOGGER << "Sampling variance/covariance of the estimates of Vg and Ve:" << std::endl;
    LOGGER << hinv << std::endl;

    LOGGER << "\nSource\tVariance\tSE" << std::endl;
    LOGGER << "Vg" << "\t" << varcomp[0] << "\t" << sqrt(hinv(0, 0)) << std::endl;
    LOGGER << "Ve" << "\t" << varcomp[1] << "\t" << sqrt(hinv(1, 1)) << std::endl;
    LOGGER << "Vp" << "\t" << variance_phenotypic << std::endl;

    for (int i = 0; i < n_comp; i++) {
        components_[i].resize(0, 0);
    }
    components_.resize(0);

    double zsq = variance_genetic * variance_genetic / hinv(0, 0);
    double p_value = stat_lib::pchisqd1(zsq);

    LOGGER << "\nHeritability = " << variance_genetic / variance_phenotypic << " (Pval = " << p_value << ")" << std::endl;

    if (p_value > 0.05) {
        is_sig = false;
    } else {
        is_sig = true;
    }

    return variance_genetic;
}

double FastFAM::sp_reml_2df(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& is_sig, const double rho, double& log_likelihood) {
    int n_comp = 2;

    int sample_count = pheno_values.size();
    int n_covar = covar_.cols();

    components_.resize(2);
    components_[0] = fam;
    components_[1].resize(sample_count, sample_count);
    components_[1].setIdentity();

    double variance_phenotypic = pheno_values.array().square().sum() / (sample_count - 1);

    std::vector<int> trails = {101, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16};
    double max_variance_genetic = variance_phenotypic * options_d_["h2_limit"];
    double start = 0;
    double end = max_variance_genetic;
    double end_log_likelihood = 0;
    std::vector<bool> b_end_nan(trails.size());
    std::vector<double> starts(trails.size());
    std::vector<double> ends(trails.size());
    std::vector<double> steps(trails.size());

    bool b_reml = false;
    std::ofstream out;
    if (options_.find("reml_detail") != options_.end()) {
        b_reml = true;
        out.open(options_["out"] + ".reml");
        if (!out) {
            LOGGER.e(0, "Error to open the " + options_["out"] + ".reml");
        }

        out << std::setprecision(std::numeric_limits<double>::digits10);
        out << "index\tlogL\tVg\tVe" << std::endl;
    }

    for (std::size_t iter = 0; iter < trails.size(); iter++) {
        int n_trails = trails[iter];
        double step = (end - start) / (n_trails - 1);
        std::vector<double> varcomps(n_trails);
        std::vector<double> log_ls(n_trails);

        #pragma omp parallel for
        for (int i = 0; i < n_trails; i++) {
            std::vector<double> varcomp(n_comp);
            varcomp[0] = start + i * step;
            varcomp[1] = variance_phenotypic - varcomp[0];
            double log_l;
            log_lreml(pheno_values, varcomp, log_l);
            varcomps[i] = varcomp[0];
            log_ls[i] = log_l;
        }

        double max_log_likelihood = -1e300;
        double max_varcomp = 0;

        int max_index = 0;
        for (int i = 0; i < n_trails; i++) {
            double log_l = log_ls[i];
            if (log_l > max_log_likelihood) {
                max_log_likelihood = log_l;
                max_varcomp = varcomps[i];
                max_index = i;
            }
        }
        if (max_index == 0) {
            start = varcomps[max_index];
            end = varcomps[max_index + 1];
            end_log_likelihood = log_ls[max_index + 1];
        } else if (max_index == n_trails - 1) {
            start = varcomps[max_index - 1];
            end = varcomps[max_index];
            end_log_likelihood = log_ls[max_index];
        } else {
            start = varcomps[max_index - 1];
            end = varcomps[max_index + 1];
            end_log_likelihood = log_ls[max_index + 1];
        }

        if (b_reml) {
            for (std::size_t i = 0; i < log_ls.size(); i++) {
                out << i << "\t" << log_ls[i] << "\t" << varcomps[i] << "\t" << variance_phenotypic - varcomps[i] << std::endl;
            }
            out << "----------------------------" << std::endl;
        }

        if (!std::isfinite(end_log_likelihood)) {
            b_end_nan[iter] = true;
        } else {
            b_end_nan[iter] = false;
        }
        starts[iter] = start;
        ends[iter] = end;
        steps[iter] = step;

        LOGGER << "Iteration " << iter + 1 << ", step size: " << step << ", logL: " << max_log_likelihood
               << ". Vg: " << max_varcomp
               << ", searching range: " << start << " to " << end << std::endl;
    }

    if (b_reml) {
        out.close();
    }

    double variance_genetic = (start + end) / 2.0;
    double variance_residual = variance_phenotypic - variance_genetic;

    if (b_reml) {
        LOGGER << "\n"
               << "Up boundary detail: " << std::endl;
        LOGGER << "  " << "iter\tstep\tstart\tend\tendNAN" << std::endl;
        LOGGER << std::boolalpha;
        for (std::size_t iter = 0; iter < trails.size(); iter++) {
            LOGGER << "  " << iter << "\t" << steps[iter] << "\t" << starts[iter] << "\t" << ends[iter] << "\t" << b_end_nan[iter] << std::endl;
        }
        LOGGER << std::endl;
    }

    if (b_end_nan[0] && variance_residual < 0) {
        std::streamsize ss = std::cout.precision();
        LOGGER << "Best guess Vg "
               << std::setprecision(std::numeric_limits<double>::digits10)
               << "range: " << start << " to " << end
               << ", Vp: " << variance_phenotypic << std::setprecision(ss) << std::endl;
        LOGGER.e(0, "fastGWA-REML can't converge.");
    }

    if (max_variance_genetic - end <= 1e-10) {
        std::streamsize ss = std::cout.precision();
        LOGGER << "Best guess Vg "
               << std::setprecision(std::numeric_limits<double>::digits10)
               << "range: " << start << " to " << end
               << ", Vp: " << variance_phenotypic << std::setprecision(ss) << std::endl;

        LOGGER.e(0, "fastGWA-REML can't converge, hit upper limit!");
    }

    LOGGER << "fastGWA-REML converged." << std::endl;

    double log_l;
    Eigen::MatrixXd hinv(n_comp, n_comp);
    std::vector<double> varcomp(n_comp);
    varcomp[0] = variance_genetic;
    varcomp[1] = variance_residual;
    log_lreml(pheno_values, varcomp, log_l, hinv.data());

    LOGGER << "logL: " << log_l << std::endl;

    log_likelihood = log_l;

    LOGGER << "Sampling variance/covariance of the estimates of Vg and Ve:" << std::endl;
    LOGGER << hinv << std::endl;

    LOGGER << "\nSource\tVariance\tSE" << std::endl;
    LOGGER << "Vg" << "\t" << varcomp[0] << "\t" << sqrt(hinv(0, 0)) << std::endl;
    LOGGER << "Ve" << "\t" << varcomp[1] << "\t" << sqrt(hinv(1, 1)) << std::endl;
    LOGGER << "Vp" << "\t" << variance_phenotypic << std::endl;

    for (int i = 0; i < n_comp; i++) {
        components_[i].resize(0, 0);
    }
    components_.resize(0);

    double zsq = variance_genetic * variance_genetic / hinv(0, 0);
    double p_value = stat_lib::pchisqd1(zsq);

    LOGGER << "\nHeritability = " << variance_genetic / variance_phenotypic << " (Pval = " << p_value << ")" << std::endl;

    if (p_value > 0.05) {
        is_sig = false;
    } else {
        is_sig = true;
    }

    return variance_genetic;
}

void FastFAM::grammar_func(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    int n_marker = marker_index.size();
    static thread_local GenoBufItem item;
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < n_marker; i++) {
        int index_cur_marker = num_grammar_markers_ + i;
        item.valid_ = false;
        item.extracted_marker_index_ = marker_index[i];
        geno_->get_geno_double(genobuf, i, &item);
        b_valids_[index_cur_marker] = item.valid_;
        if (item.valid_) {
            Eigen::Map<Eigen::VectorXd> cur_geno(item.geno_.data(), num_indi_);
            condition_covar_reg(cur_geno);
            Eigen::VectorXd inverse_variance_genotype = solver_.solve(cur_geno);
            double genotype_inverse_variance_genotype = cur_geno.dot(inverse_variance_genotype);
            double genotype_inverse_variance_phenotype = cur_geno.dot(inverse_variance_phenotype_);
            double chisq_statistic = genotype_inverse_variance_phenotype * genotype_inverse_variance_phenotype / genotype_inverse_variance_genotype;

            v_chisq_[index_cur_marker] = chisq_statistic;

            if (chisq_statistic < 5) {
                double genotype_squared_norm = cur_geno.dot(cur_geno);
                double grammar_gamma_sum = genotype_inverse_variance_genotype / genotype_squared_norm;
                grammar_gamma_estimates_[index_cur_marker] = grammar_gamma_sum;
            } else {
                b_valids_[index_cur_marker] = false;
            }
        }
    }
    num_grammar_markers_ += n_marker;
}

void FastFAM::grammar(SpMat& fam, double variance_genetic, double variance_residual) {
    int num_marker_rand = 2000; // 1000 -> 2000, longda
    int soft_cap = 1000;        // a soft cap to stop the grammar-gamma approx, longda

    LOGGER.i(0, "\nTuning parameters using " + std::to_string(num_marker_rand) + " null SNPs...");

    SpMat eye(fam.rows(), fam.cols());
    eye.setIdentity();

    fam *= variance_genetic;
    fam += eye * variance_residual;

    LOGGER.ts("tuning");
    solver_.compute(fam);
    if (solver_.info() != Eigen::Success) {
        LOGGER.e(0, "the V matrix is not invertible.");
    }
    inverse_variance_phenotype_ = solver_.solve(pheno_vec_);

    // get 1000 random SNPs
    auto total_markers_index = marker_->get_extract_index_autosome();
    const int num_extracted_markers = static_cast<int>(total_markers_index.size());
    if (num_extracted_markers < num_marker_rand) {
        LOGGER.e(0, "can't read " + std::to_string(num_marker_rand) + " SNPs from autosomes for tuning.");
    }
    std::default_random_engine generator;
    uint32_t random_seed;
    if (options_d_["seed"] == 0) {
        random_seed = pheno_->get_seed();
    } else {
        random_seed = options_d_["seed"];
        LOGGER << "Seed used: " << random_seed << std::endl;
    }
    generator.seed(random_seed);
    std::uniform_int_distribution<uint32_t> distribution(0, total_markers_index.size() - 1);
    std::vector<uint32_t> seq_marker_index(num_marker_rand);

    for (int i = 0; i < num_marker_rand; i++) {
        seq_marker_index[i] = distribution(generator);
    }
    std::sort(seq_marker_index.begin(), seq_marker_index.end());
    auto last = std::unique(seq_marker_index.begin(), seq_marker_index.end());
    seq_marker_index.erase(last, seq_marker_index.end());

    num_marker_rand = seq_marker_index.size();
    std::vector<uint32_t> marker_index(num_marker_rand);
    std::transform(seq_marker_index.begin(), seq_marker_index.end(), marker_index.begin(), [&total_markers_index](size_t pos) { return total_markers_index[pos]; });

    int n_marker = 100;

    // get previous threshold
    double pre_af = geno_->get_maf();
    double pre_info = geno_->get_filter_info();
    double pre_miss = geno_->get_filter_miss();
    if (options_.find("c-inf-no-filter") != options_.end()) {
        if (pre_af < 0.01) {
            geno_->set_maf(0.01);
        }
        if (pre_info < 0.3 && has_info_) {
            geno_->set_filter_info(0.3);
        }
        if (pre_miss < 0.9) {
            geno_->set_filter_miss(0.9);
        }
    }

    v_chisq_.resize(num_marker_rand);
    grammar_gamma_estimates_.resize(num_marker_rand);
    b_valids_.resize(num_marker_rand);
    num_grammar_markers_ = 0;

    LOGGER << "  reading genotypes..." << std::endl;
    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> call_backs;
    call_backs.emplace_back(std::bind(&FastFAM::grammar_func, this, std::placeholders::_1, std::placeholders::_2));
    geno_->loop_double(marker_index, n_marker, true, true, false, false, call_backs);

    if (num_marker_rand != num_grammar_markers_) {
        LOGGER.e(0, "some SNPs cannot be read successfully!");
    }

    // reset back
    geno_->set_maf(pre_af);
    geno_->set_filter_info(pre_info);
    geno_->set_filter_miss(pre_miss);

    double grammar_gamma_sum = 0;
    int n_valid_null = 0;

    std::ofstream o_inf;
    bool out_inf = false;
    if (options_.find("c-inf") != options_.end()) {
        o_inf.open(options_["out"] + ".cinf");
        if (!o_inf.is_open()) {
            LOGGER.e(0, "can't open [" + options_["out"] + ".cinf] to write.");
        }
        o_inf << "CHR\tSNP\tPOS\tA1\tA2\tcinf\tchisq" << std::endl;
        out_inf = true;
    }
    for (int i = 0; i < num_marker_rand; i++) {
        if (b_valids_[i]) {
            grammar_gamma_sum += grammar_gamma_estimates_[i];
            n_valid_null++;
            if (out_inf) {
                o_inf << marker_->get_marker_str_extract(marker_index[i]) << "\t" << grammar_gamma_estimates_[i] << "\t" << v_chisq_[i] << std::endl;
            }
            // added by longda.
            if (i >= soft_cap && n_valid_null >= n_marker) {
                LOGGER << "Tuning of Gamma finished at the " << i << "th SNP." << std::endl;
                break;
            }
        }
    }
    if (out_inf) {
        o_inf.close();
    }

    if (n_valid_null < 100) {
        LOGGER.e(0, "not enough valid null SNPs (<100). \nYou may check if too variants are removed by a filter, e.g., MAF.");
    }

    grammar_gamma_ = grammar_gamma_sum / n_valid_null;
    LOGGER.i(0, "Mean GRAMMAR-Gamma value = " + std::to_string(grammar_gamma_));
    LOGGER << "Tuning of Gamma finished " << LOGGER.tp("tuning") << " seconds." << std::endl;
    inverse_variance_phenotype_scaled_ = inverse_variance_phenotype_.array() / grammar_gamma_;
    v_chisq_.resize(0);
    grammar_gamma_estimates_.resize(0);
    b_valids_.resize(0);

    if (inverse_variance_phenotype_scaled_.size() != num_indi_) {
        LOGGER.e(0, "inconsistent sample size - there may be some unknown bugs.");
    }
    if (options_.find("save_resi") != options_.end()) {
        std::ofstream oresi((options_["out"] + ".fastGWA.residual").c_str());
        std::ofstream ogam((options_["out"] + ".fastGWA.gamma").c_str());
        if ((!ogam) || (!oresi)) {
            LOGGER.e(0, "can't write fastGWA-MLM parameters to the file.");
        }
        ogam << grammar_gamma_ << std::endl;
        ogam.close();

        const int num_individuals = static_cast<int>(num_indi_);
        for (int i = 0; i < num_individuals; i++) {
            oresi << (pheno_->get_id(i, i, "\t")[0]) << "\t" << inverse_variance_phenotype_scaled_[i] << "\n";
        }
        oresi.close();
        LOGGER << "Saved GRAMMAR-Gamma residual to [" << options_["out"] << ".fastGWA(.residual, .gamma)" << "]." << std::endl;
    }
}

void FastFAM::inverse_fam(SpMat& fam, double variance_genetic, double variance_residual) {
    LOGGER.i(0, "\nInverting the variance-covariance matrix by " + options_["inv_method"] + " (This may take a long time)...");
    LOGGER.ts("INVERSE_FAM");
    SpMat eye(fam.rows(), fam.cols());
    eye.setIdentity();

    // covariance matrix

    fam *= variance_genetic;
    fam += eye * variance_residual;

    // inverse
    if (options_["inv_method"] == "ldlt") {
        Eigen::SimplicialLDLT<SpMat> ldlt_solver;
        ldlt_solver.compute(fam);

        if (ldlt_solver.info() != Eigen::Success) {
            LOGGER.e(0, "the sparse GRM is not invertible.");
        }

        inverse_variance_ = ldlt_solver.solve(eye);
    } else {
        LOGGER.e(0, "unknown matrix inverse method.");
    }

    LOGGER.i(0, "The V matrix inverted in " + std::to_string(LOGGER.tp("INVERSE_FAM")) + " sec.");
}

void FastFAM::calculate_gwa_marker(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {

    // Recomputed per call so a run cannot inherit another instance's cached
    // phenotype/covariate state.
    const double i_n = 1.0 / (num_indi_ - (covar_flag_ ? covar_.cols() : 1.0) - 1.0);
    const double s_sy = pheno_vec_.dot(pheno_vec_);

    int marker_count = marker_index.size();
    std::vector<uint8_t> is_valids(marker_count);
    static thread_local GenoBufItem item;

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < marker_count; i++) {
        item.valid_ = false;
        item.extracted_marker_index_ = marker_index[i];
        geno_->get_geno_double(genobuf, i, &item);

        af_[i] = (float)item.af_;
        count_markers_[i] = item.n_valid_n_;
        info_[i] = item.info_;
        is_valids[i] = item.valid_;
        if (!item.valid_) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> x_mat(item.geno_.data(), num_indi_);
        condition_covar_reg(x_mat);

        double inverse_effect_information = 1.0 / x_mat.dot(x_mat);
        double genotype_inverse_variance_phenotype = x_mat.dot(pheno_vec_);
        double beta_estimate = inverse_effect_information * genotype_inverse_variance_phenotype;
        double sse = (s_sy - beta_estimate * genotype_inverse_variance_phenotype) * i_n;
        double se_estimate = sqrt(sse * inverse_effect_information);
        double z_statistic = beta_estimate / se_estimate;

        beta_[i] = (float)beta_estimate;
        se_[i] = (float)se_estimate;
        pval_[i] = stat_lib::pchisqd1(z_statistic * z_statistic);
    }

    output_res(is_valids, marker_index);
}

void FastFAM::calculate_gwa(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {

    if (b_save_bin_) {
        // Keep the byte-for-byte save-bin output on the original per-marker path.
        calculate_gwa_marker(genobuf, marker_index);
        return;
    }

    // Recomputed per call so a run cannot inherit another instance's cached
    // phenotype/covariate state.
    const double i_n = 1.0 / (num_indi_ - (covar_flag_ ? covar_.cols() : 1.0) - 1.0);
    const double s_sy = pheno_vec_.dot(pheno_vec_);

    int marker_count = marker_index.size();
    std::vector<uint8_t> is_valids(marker_count);
    static thread_local GenoBufItem item;
    // Bound the decoded genotype block to roughly 8 MB.
    const int batch_size = std::max(1, std::min(64, (int)(8 * 1024 * 1024 / (num_indi_ * sizeof(double)))));
    Eigen::MatrixXd genotype_matrix(num_indi_, std::min(batch_size, marker_count));

    for (int start = 0; start < marker_count; start += batch_size) {
        int cur_size = std::min(batch_size, marker_count - start);
        auto xcur = genotype_matrix.leftCols(cur_size);

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            item.valid_ = false;
            item.extracted_marker_index_ = marker_index[i];
            geno_->get_geno_double(genobuf, i, &item);

            af_[i] = (float)item.af_;
            count_markers_[i] = item.n_valid_n_;
            info_[i] = item.info_;
            is_valids[i] = item.valid_;
            if (item.valid_) {
                memcpy(xcur.col(j).data(), item.geno_.data(), num_indi_ * sizeof(double));
            } else {
                xcur.col(j).setZero();
            }
        }

        if (covar_flag_) {
            Eigen::MatrixXd projected = covar_ * (covariate_pseudo_inverse_ * xcur);
            xcur -= projected;
        }

        Eigen::VectorXd x2 = xcur.colwise().squaredNorm();
        Eigen::VectorXd xp = xcur.transpose() * pheno_vec_;
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            if (!is_valids[i]) {
                continue;
            }
            double inverse_effect_information = 1.0 / x2[j];
            double beta_estimate = inverse_effect_information * xp[j];
            double sse = (s_sy - beta_estimate * xp[j]) * i_n;
            double se_estimate = sqrt(sse * inverse_effect_information);
            double z_statistic = beta_estimate / se_estimate;

            beta_[i] = (float)beta_estimate;
            se_[i] = (float)se_estimate;
            pval_[i] = stat_lib::pchisqd1(z_statistic * z_statistic);
        }
    }

    output_res(is_valids, marker_index);
}

void FastFAM::decode_geno_block(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index, int start, int count,
                                Eigen::MatrixXd& genotype_matrix, std::vector<uint8_t>& is_valids) {
    static thread_local GenoBufItem item;
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < count; j++) {
        int i = start + j;
        item.valid_ = false;
        item.extracted_marker_index_ = marker_index[i];
        geno_->get_geno_double(genobuf, i, &item);

        af_[i] = (float)item.af_;
        count_markers_[i] = item.n_valid_n_;
        info_[i] = item.info_;
        is_valids[i] = item.valid_;
        if (item.valid_) {
            memcpy(genotype_matrix.col(j).data(), item.geno_.data(), num_indi_ * sizeof(double));
        } else {
            genotype_matrix.col(j).setZero();
        }
    }
}

void FastFAM::calculate_gwa_2df(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    const char* omp_threads = std::getenv("OMP_NUM_THREADS");
    const bool multi_threaded = omp_threads != nullptr && std::atoi(omp_threads) > 1;
    if (b_save_bin_ || multi_threaded) {
        // Keep the byte-for-byte save-bin output on the original per-marker
        // path. The model-based 2df path also falls back when several BLAS
        // threads make the small block projections cost more than they save.
        calculate_gwa_2df_marker(genobuf, marker_index);
        return;
    }

    // Recomputed per call so a run cannot inherit another instance's cached
    // phenotype/covariate state.
    const double i_n = 1.0 / (num_indi_ - (covar_flag_ ? covar_.cols() : 1.0) - 2.0);
    const double s_sy = pheno_vec_.dot(pheno_vec_);

    int marker_count = marker_index.size();
    std::vector<uint8_t> is_valids(marker_count);
    const int batch_size = std::max(1, std::min(16, (int)(8 * 1024 * 1024 / (num_indi_ * sizeof(double)))));
    const int block_cap = std::min(batch_size, marker_count);
    Eigen::MatrixXd genotype_matrix(num_indi_, block_cap);
    static thread_local Eigen::VectorXd g_times_envir;

    for (int start = 0; start < marker_count; start += batch_size) {
        int cur_size = std::min(batch_size, marker_count - start);
        auto xcur = genotype_matrix.leftCols(cur_size);

        decode_geno_block(genobuf, marker_index, start, cur_size, genotype_matrix, is_valids);

        if (covar_flag_) {
            // Project once per block; the small covariate_pseudo_inverse_ * genotype_matrix product lets the
            // subtraction accumulate directly into genotype_matrix.
            Eigen::MatrixXd hx = covariate_pseudo_inverse_ * xcur;
            xcur.noalias() -= covar_ * hx;
        }

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            if (!is_valids[i]) {
                continue;
            }

            Eigen::Map<const Eigen::VectorXd> x_mat(xcur.col(j).data(), num_indi_);
            double x_x = x_mat.dot(x_mat);
            double x_p = x_mat.dot(pheno_vec_);

            g_times_envir.resize(num_indi_);
            g_times_envir = x_mat.cwiseProduct(envir_vec_scaled_);
            const double g_mean = g_times_envir.mean();
            g_times_envir.array() -= g_mean;

            double xenvir_x = g_times_envir.dot(x_mat);
            double xenvir_xenvir = g_times_envir.dot(g_times_envir);
            double xenvir_p = g_times_envir.dot(pheno_vec_);

            Eigen::Matrix2d ngtv_2nd_deri;
            ngtv_2nd_deri(0, 0) = x_x;
            ngtv_2nd_deri(0, 1) = ngtv_2nd_deri(1, 0) = xenvir_x;
            ngtv_2nd_deri(1, 1) = xenvir_xenvir;

            Eigen::Matrix2d ngtv_2nd_deri_inv = ngtv_2nd_deri.inverse();

            Eigen::Vector2d first_deri;
            first_deri(0) = x_p;
            first_deri(1) = xenvir_p;

            Eigen::Vector2d beta_estimate = ngtv_2nd_deri_inv * first_deri;
            double sse = (s_sy - beta_estimate[0] * x_p - beta_estimate[1] * xenvir_p) * i_n;

            double se_geno_value = sqrt(sse * ngtv_2nd_deri_inv(0, 0));
            double se_interaction_value = sqrt(sse * ngtv_2nd_deri_inv(1, 1));

            double chisq_statistic = first_deri.dot(ngtv_2nd_deri_inv * first_deri) / sse;
            double chisq_geno = pow(beta_estimate[0] / se_geno_value, 2);
            double chisq_interaction = pow(beta_estimate[1] / se_interaction_value, 2);

            beta_geno_[i] = (float)beta_estimate(0);
            se_geno_[i] = (float)se_geno_value;
            score_geno_[i] = (float)chisq_geno;
            p_geno_[i] = chisq_geno > 0 ? stat_lib::pchisqd1(chisq_geno) : 1;

            beta_interaction_[i] = (float)beta_estimate[1];
            se_interaction_[i] = (float)se_interaction_value;
            score_interaction_[i] = (float)chisq_interaction;
            p_interaction_[i] = chisq_interaction > 0 ? stat_lib::pchisqd1(chisq_interaction) : 1;

            cov_geno_interaction_[i] = (float)(sse * ngtv_2nd_deri_inv(0, 1));

            score_[i] = (float)chisq_statistic;
            pval_[i] = chisq_statistic > 0 ? stat_lib::pchisqd2(chisq_statistic) : 1;
        }
    }

    output_res_2df(is_valids, marker_index);
}

void FastFAM::calculate_gwa_2df_marker(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    // Recomputed per call so a run cannot inherit another instance's cached
    // phenotype/covariate state.
    const double i_n = 1.0 / (num_indi_ - (covar_flag_ ? covar_.cols() : 1.0) - 2.0);
    const double s_sy = pheno_vec_.dot(pheno_vec_);

    int marker_count = marker_index.size();
    std::vector<uint8_t> is_valids(marker_count);
    static thread_local GenoBufItem item;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        uint32_t cur_marker = marker_index[i];
        item.valid_ = false;
        item.extracted_marker_index_ = cur_marker;

        geno_->get_geno_double(genobuf, i, &item);

        af_[i] = (float)item.af_;
        count_markers_[i] = item.n_valid_n_;
        info_[i] = item.info_;
        is_valids[i] = item.valid_;
        if (!item.valid_) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> x_mat(item.geno_.data(), num_indi_);

        condition_covar_reg(x_mat);
        Eigen::VectorXd g_times_envir(num_indi_);
        g_times_envir = x_mat.cwiseProduct(envir_vec_scaled_);
        // center g_times_envir
        g_times_envir -= Eigen::VectorXd::Ones(g_times_envir.size()) * (g_times_envir.mean());

        double x_x = x_mat.dot(x_mat);
        double xenvir_x = g_times_envir.dot(x_mat);
        double xenvir_xenvir = g_times_envir.dot(g_times_envir);

        double x_p = pheno_vec_.dot(x_mat);
        double xenvir_p = pheno_vec_.dot(g_times_envir);

        Eigen::VectorXd first_deri(2);
        // here the first_deri is not the first derivative of likelihood function. first_deri times variance of residual will be the first derivative
        first_deri(0) = x_p;
        first_deri(1) = xenvir_p;

        // here the ngtv_2nd_deri is not the negative second derivative of likelihood function. ngtv_2nd_deri times variance of residual will be the negative second derivative
        Eigen::MatrixXd ngtv_2nd_deri(2, 2);
        ngtv_2nd_deri(0, 0) = x_x;
        ngtv_2nd_deri(0, 1) = ngtv_2nd_deri(1, 0) = xenvir_x;
        ngtv_2nd_deri(1, 1) = xenvir_xenvir;

        Eigen::MatrixXd ngtv_2nd_deri_inv = ngtv_2nd_deri.inverse();

        Eigen::VectorXd beta_estimate = ngtv_2nd_deri_inv * first_deri;

        double sse = (s_sy - beta_estimate[0] * x_p - beta_estimate[1] * xenvir_p) * i_n;

        Eigen::VectorXd se_estimate(2);
        se_estimate(0) = sqrt(sse * ngtv_2nd_deri_inv(0, 0));
        se_estimate(1) = sqrt(sse * ngtv_2nd_deri_inv(1, 1));

        double chisq_statistic = first_deri.dot(ngtv_2nd_deri_inv * first_deri) / sse;
        double chisq_geno = pow(beta_estimate[0] / se_estimate[0], 2);
        double chisq_interaction = pow(beta_estimate[1] / se_estimate[1], 2);

        beta_geno_[i] = (float)beta_estimate(0);
        se_geno_[i] = (float)se_estimate(0);
        score_geno_[i] = (float)chisq_geno;

        if (chisq_geno > 0) {
            p_geno_[i] = stat_lib::pchisqd1(chisq_geno);
        } else {
            p_geno_[i] = 1;
        }

        beta_interaction_[i] = (float)beta_estimate[1];
        se_interaction_[i] = (float)se_estimate[1];
        score_interaction_[i] = (float)chisq_interaction;

        if (chisq_interaction > 0) {
            p_interaction_[i] = stat_lib::pchisqd1(chisq_interaction);
        } else {
            p_interaction_[i] = 1;
        }

        cov_geno_interaction_[i] = (float)(sse * ngtv_2nd_deri_inv(0, 1));

        score_[i] = (float)chisq_statistic;
        if (chisq_statistic > 0) {
            pval_[i] = stat_lib::pchisqd2(chisq_statistic);
        } else {
            pval_[i] = 1;
        }
    }

    output_res_2df(is_valids, marker_index);
}

void FastFAM::calculate_gwa_2df_sandwich(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    if (b_save_bin_) {
        // Keep the byte-for-byte save-bin output on the original per-marker path.
        calculate_gwa_2df_sandwich_marker(genobuf, marker_index);
        return;
    }

    int marker_count = marker_index.size();
    std::vector<uint8_t> is_valids(marker_count);
    const int batch_size = std::max(1, std::min(64, (int)(8 * 1024 * 1024 / (num_indi_ * sizeof(double)))));
    const int block_cap = std::min(batch_size, marker_count);
    Eigen::MatrixXd genotype_matrix(num_indi_, block_cap);
    Eigen::MatrixXd projected(num_indi_, block_cap);
    const double* envir_ptr = envir_vec_scaled_.data();
    const double* y_ptr = pheno_vec_.data();

    for (int start = 0; start < marker_count; start += batch_size) {
        int cur_size = std::min(batch_size, marker_count - start);
        auto xcur = genotype_matrix.leftCols(cur_size);

        decode_geno_block(genobuf, marker_index, start, cur_size, genotype_matrix, is_valids);

        if (covar_flag_) {
            auto projected_cur = projected.leftCols(cur_size);
            projected_cur.noalias() = covar_ * (covariate_pseudo_inverse_ * xcur);
            xcur -= projected_cur;
        }

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            if (!is_valids[i]) {
                continue;
            }

            const double* x_col = xcur.col(j).data();
            double x_x = 0, x_p = 0, g_sum = 0;
            for (uint32_t row = 0; row < num_indi_; row++) {
                const double x_value = x_col[row];
                x_x += x_value * x_value;
                x_p += x_value * y_ptr[row];
                g_sum += x_value * envir_ptr[row];
            }
            const double g_mean = g_sum / num_indi_;

            double xenvir_x = 0, xenvir_xenvir = 0, xenvir_p = 0;
            for (uint32_t row = 0; row < num_indi_; row++) {
                const double x_value = x_col[row];
                const double g_value = x_value * envir_ptr[row] - g_mean;
                xenvir_x += g_value * x_value;
                xenvir_xenvir += g_value * g_value;
                xenvir_p += g_value * y_ptr[row];
            }

            Eigen::Matrix2d ngtv_2nd_deri;
            ngtv_2nd_deri(0, 0) = x_x;
            ngtv_2nd_deri(0, 1) = ngtv_2nd_deri(1, 0) = xenvir_x;
            ngtv_2nd_deri(1, 1) = xenvir_xenvir;

            Eigen::Matrix2d ngtv_2nd_deri_inv = ngtv_2nd_deri.inverse();

            Eigen::Vector2d first_deri;
            first_deri(0) = x_p;
            first_deri(1) = xenvir_p;

            Eigen::Vector2d beta_estimate = ngtv_2nd_deri_inv * first_deri;

            const double a00 = ngtv_2nd_deri_inv(0, 0);
            const double a01 = ngtv_2nd_deri_inv(0, 1);
            const double a11 = ngtv_2nd_deri_inv(1, 1);

            double b00 = 0, b01 = 0, b11 = 0;
            for (uint32_t row = 0; row < num_indi_; row++) {
                const double x_value = x_col[row];
                const double g_value = x_value * envir_ptr[row] - g_mean;
                const double hat = a00 * x_value * x_value + 2.0 * a01 * x_value * g_value + a11 * g_value * g_value;
                const double residual = y_ptr[row] - x_value * beta_estimate[0] - g_value * beta_estimate[1];
                const double corrected = residual * residual / (1.0 - hat);
                b00 += x_value * x_value * corrected;
                b01 += x_value * g_value * corrected;
                b11 += g_value * g_value * corrected;
            }

            // sandwich variance is (-A)^(-1) * B * (-A)^(-1)
            const double s00 = a00 * a00 * b00 + 2.0 * a00 * a01 * b01 + a01 * a01 * b11;
            const double s01 = a00 * a01 * b00 + (a00 * a11 + a01 * a01) * b01 + a01 * a11 * b11;
            const double s11 = a01 * a01 * b00 + 2.0 * a01 * a11 * b01 + a11 * a11 * b11;

            if (!std::isnan(s00 + s01 + s01 + s11)) {
                const double det = s00 * s11 - s01 * s01;
                double chisq_statistic = (beta_estimate[0] * (s11 * beta_estimate[0] - s01 * beta_estimate[1]) + beta_estimate[1] * (s00 * beta_estimate[1] - s01 * beta_estimate[0])) / det;

                double se_geno_value = sqrt(s00);
                double se_interaction_value = sqrt(s11);

                double chisq_geno = pow(beta_estimate[0] / se_geno_value, 2);
                double chisq_interaction = pow(beta_estimate[1] / se_interaction_value, 2);

                beta_geno_[i] = (float)beta_estimate(0);
                se_geno_[i] = (float)se_geno_value;
                score_geno_[i] = (float)chisq_geno;
                p_geno_[i] = chisq_geno > 0 ? stat_lib::pchisqd1(chisq_geno) : 1;

                beta_interaction_[i] = (float)beta_estimate[1];
                se_interaction_[i] = (float)se_interaction_value;
                score_interaction_[i] = (float)chisq_interaction;
                p_interaction_[i] = chisq_interaction > 0 ? stat_lib::pchisqd1(chisq_interaction) : 1;

                cov_geno_interaction_[i] = (float)s01;

                score_[i] = (float)chisq_statistic;
                pval_[i] = chisq_statistic > 0 ? stat_lib::pchisqd2(chisq_statistic) : 1;
            }
        }
    }

    output_res_2df(is_valids, marker_index);
}

void FastFAM::calculate_gwa_2df_sandwich_marker(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {

    int marker_count = marker_index.size();
    std::vector<uint8_t> is_valids(marker_count);
    static thread_local GenoBufItem item;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        uint32_t cur_marker = marker_index[i];
        item.valid_ = false;
        item.extracted_marker_index_ = cur_marker;

        geno_->get_geno_double(genobuf, i, &item);

        af_[i] = (float)item.af_;
        count_markers_[i] = item.n_valid_n_;
        info_[i] = item.info_;
        is_valids[i] = item.valid_;
        if (!item.valid_) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> x_mat(item.geno_.data(), num_indi_);
        condition_covar_reg(x_mat);
        Eigen::VectorXd g_times_envir(num_indi_);
        g_times_envir = x_mat.cwiseProduct(envir_vec_scaled_);
        // center g_times_envir
        g_times_envir -= Eigen::VectorXd::Ones(g_times_envir.size()) * (g_times_envir.mean());

        double x_x = x_mat.dot(x_mat);
        double xenvir_x = g_times_envir.dot(x_mat);
        double xenvir_xenvir = g_times_envir.dot(g_times_envir);

        double x_p = pheno_vec_.dot(x_mat);
        double xenvir_p = pheno_vec_.dot(g_times_envir);

        Eigen::VectorXd first_deri(2);
        // here the first_deri is not the first derivative of likelihood function. first_deri times variance of residual will be the first derivative
        first_deri(0) = x_p;
        first_deri(1) = xenvir_p;

        // here the ngtv_2nd_deri is not the negative second derivative of likelihood function. ngtv_2nd_deri times variance of residual will be the negative second derivative
        // -A matrix is ngtv_2nd_deri
        Eigen::MatrixXd ngtv_2nd_deri(2, 2);
        ngtv_2nd_deri(0, 0) = x_x;
        ngtv_2nd_deri(0, 1) = ngtv_2nd_deri(1, 0) = xenvir_x;
        ngtv_2nd_deri(1, 1) = xenvir_xenvir;

        // (-A)^(-1) is ngtv_2nd_deri_inv
        Eigen::MatrixXd ngtv_2nd_deri_inv = ngtv_2nd_deri.inverse();

        Eigen::MatrixXd z_mat(x_mat.size(), 2);
        z_mat.col(0) = x_mat;
        z_mat.col(1) = g_times_envir;

        Eigen::MatrixXd z_ngtv_2nd_deri_inv = z_mat * ngtv_2nd_deri_inv;
        Eigen::MatrixXd hat_diagonal = (z_ngtv_2nd_deri_inv.cwiseProduct(z_mat)).rowwise().sum();

        Eigen::VectorXd beta_estimate = ngtv_2nd_deri_inv * first_deri;

        Eigen::VectorXd residual = pheno_vec_ - x_mat * beta_estimate[0] - g_times_envir * beta_estimate[1];
        Eigen::VectorXd residual_square = residual.cwiseProduct(residual);
        Eigen::VectorXd corrected_residual_square = residual_square.cwiseProduct((Eigen::VectorXd::Ones(hat_diagonal.size()) * (1.0) - hat_diagonal).cwiseInverse());

        // B matrix is b_mat
        Eigen::MatrixXd b_mat(2, 2);
        Eigen::VectorXd x_corrected_residual_square = x_mat.cwiseProduct(corrected_residual_square);
        Eigen::VectorXd xenvir_corrected_residual_square = g_times_envir.cwiseProduct(corrected_residual_square);
        b_mat(0, 0) = x_corrected_residual_square.dot(x_mat);
        b_mat(0, 1) = b_mat(1, 0) = x_corrected_residual_square.dot(g_times_envir);
        b_mat(1, 1) = xenvir_corrected_residual_square.dot(g_times_envir);

        // sandwich variance estimator is (-A)^(-1) * B * (-A)^(-1)
        Eigen::MatrixXd sandwich_variance = ngtv_2nd_deri_inv * b_mat * ngtv_2nd_deri_inv;

        if (std::isnan(sandwich_variance.sum()) == 0) {
            double chisq_statistic = beta_estimate.dot(sandwich_variance.inverse() * beta_estimate);

            Eigen::VectorXd se_estimate(2);
            se_estimate(0) = sqrt(sandwich_variance(0, 0));
            se_estimate(1) = sqrt(sandwich_variance(1, 1));

            double chisq_geno = pow(beta_estimate[0] / se_estimate[0], 2);
            double chisq_interaction = pow(beta_estimate[1] / se_estimate[1], 2);

            beta_geno_[i] = (float)beta_estimate(0);
            se_geno_[i] = (float)se_estimate(0);
            score_geno_[i] = (float)chisq_geno;

            if (chisq_geno > 0) {
                p_geno_[i] = stat_lib::pchisqd1(chisq_geno);
            } else {
                p_geno_[i] = 1;
            }

            beta_interaction_[i] = (float)beta_estimate[1];
            se_interaction_[i] = (float)se_estimate[1];
            score_interaction_[i] = (float)chisq_interaction;

            if (chisq_interaction > 0) {
                p_interaction_[i] = stat_lib::pchisqd1(chisq_interaction);
            } else {
                p_interaction_[i] = 1;
            }

            cov_geno_interaction_[i] = (float)sandwich_variance(0, 1);

            score_[i] = (float)chisq_statistic;
            if (chisq_statistic > 0) {
                pval_[i] = stat_lib::pchisqd2(chisq_statistic);
            } else {
                pval_[i] = 1;
            }
        }
    }

    output_res_2df(is_valids, marker_index);
}

template <typename T>
static void append_binary(std::vector<char>& output_buffer, size_t& offset, const T& value) {
    memcpy(output_buffer.data() + offset, &value, sizeof(T));
    offset += sizeof(T);
}

template <typename T>
static void append_float(std::string& text, T value);
template <typename T>
static void append_integer(std::string& text, T value);

void FastFAM::output_res_spa(const std::vector<uint8_t>& is_valids, const std::vector<uint32_t> marker_index) {
    int num_kept = 0;
    int marker_count = marker_index.size();
    if (b_save_bin_) {
        const std::size_t num_write = 1;
        for (int i = 0; i != marker_count; i++) {
            if (is_valids[i]) {
                num_kept++;
                os_out_ << marker_->get_marker_str_extract(marker_index[i]) << "\n";
                if (fwrite(&af_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write allele frequency to [" + s_file_name_ + ".bin].");
                }

                if (fwrite(&beta_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write beta to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&se_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write se to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&pval_[i], sizeof(double), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write p to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&padj_[i], sizeof(double), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write Padj to [" + s_file_name_ + ".bin].");
                }

                if (fwrite(&count_markers_[i], sizeof(uint32_t), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write N to [" + s_file_name_ + ".bin].");
                }
                if (has_info_) {
                    if (fwrite(&info_[i], sizeof(float), num_write, b_out_) != num_write) {
                        LOGGER.e(0, "can't write INFO score to [" + s_file_name_ + ".bin].");
                    }
                }
            }
        }
    } else {
        std::string row;
        row.reserve(256);
        for (int i = 0; i != marker_count; i++) {
            row.clear();
            row.append(marker_->get_marker_str_extract(marker_index[i]));
            row.push_back('\t');
            append_integer(row, count_markers_[i]);
            row.push_back('\t');
            if (is_valids[i]) {
                num_kept++;
                append_float(row, af_[i]);
                row.push_back('\t');
                append_float(row, test_statistic_[i]);
                row.push_back('\t');
                append_float(row, test_standard_error_[i]);
                row.push_back('\t');
                append_float(row, pval_[i]);
                row.push_back('\t');
                append_float(row, beta_[i]);
                row.push_back('\t');
                append_float(row, se_[i]);
                row.push_back('\t');
                append_float(row, padj_[i]);
                row.push_back('\t');
                append_integer(row, (int)r_converge_[i]);
            } else {
                if (!b_out_res_all_) {
                    continue;
                }
                num_kept++;
                append_float(row, af_[i]);
                row.append("\tNA\tNA\tNA\tNA\tNA\tNA\tNA");
            }
            if (has_info_) {
                row.push_back('\t');
                append_float(row, info_[i]);
            }
            row.push_back('\n');
            os_out_ << row;
        }
    }

    num_marker_output_ += num_kept;
}

template <typename T>
static void append_float(std::string& text, T value) {
    char text_buffer[32];
    auto result = std::to_chars(text_buffer, text_buffer + sizeof(text_buffer), value, std::chars_format::general, 6);
    text.append(text_buffer, result.ptr - text_buffer);
}

template <typename T>
static void append_integer(std::string& text, T value) {
    char text_buffer[32];
    auto result = std::to_chars(text_buffer, text_buffer + sizeof(text_buffer), value);
    text.append(text_buffer, result.ptr - text_buffer);
}

void FastFAM::output_res(const std::vector<uint8_t>& is_valids, const std::vector<uint32_t> marker_index) {
    int num_kept = 0;
    int marker_count = marker_index.size();
    if (b_save_bin_) {
        size_t record_size = 3 * sizeof(float) + sizeof(double) + sizeof(uint32_t);
        if (has_info_) record_size += sizeof(float);
        std::vector<char> record_buffer(marker_count * record_size);
        size_t offset = 0;
        for (int i = 0; i != marker_count; i++) {
            if (is_valids[i]) {
                num_kept++;
                os_out_ << marker_->get_marker_str_extract(marker_index[i]) << "\n";
                append_binary(record_buffer, offset, af_[i]);
                append_binary(record_buffer, offset, beta_[i]);
                append_binary(record_buffer, offset, se_[i]);
                append_binary(record_buffer, offset, pval_[i]);
                append_binary(record_buffer, offset, count_markers_[i]);
                if (has_info_) append_binary(record_buffer, offset, info_[i]);
            }
        }
        if (offset > 0 && fwrite(record_buffer.data(), 1, offset, b_out_) != offset) {
            LOGGER.e(0, "can't write binary results to [" + s_file_name_ + ".bin].");
        }
    } else {
        std::string row;
        row.reserve(256);
        for (int i = 0; i != marker_count; i++) {
            if (is_valids[i]) {
                num_kept++;
                row.clear();
                row += marker_->get_marker_str_extract(marker_index[i]);
                row += "\t";
                append_integer(row, count_markers_[i]);
                row += "\t";
                append_float(row, af_[i]);
                row += "\t";
                append_float(row, beta_[i]);
                row += "\t";
                append_float(row, se_[i]);
                row += "\t";
                append_float(row, pval_[i]);
                if (has_info_) {
                    row += "\t";
                    append_float(row, info_[i]);
                }
                row += "\n";
                os_out_.write(row.data(), row.size());
            } else {
                if (b_out_res_all_) {
                    num_kept++;
                    row.clear();
                    row += marker_->get_marker_str_extract(marker_index[i]);
                    row += "\t";
                    append_integer(row, count_markers_[i]);
                    row += "\t";
                    append_float(row, af_[i]);
                    row += "\tNA\tNA\tNA";
                    if (has_info_) {
                        row += "\t";
                        append_float(row, info_[i]);
                    }
                    row += "\n";
                    os_out_.write(row.data(), row.size());
                }
            }
        }
    }

    num_marker_output_ += num_kept;
}

void FastFAM::output_res_2df(const std::vector<uint8_t>& is_valids, const std::vector<uint32_t> marker_index) {
    int num_kept = 0;
    int marker_count = marker_index.size();
    if (b_save_bin_) {
        const std::size_t num_write = 1;
        for (int i = 0; i != marker_count; i++) {
            if (is_valids[i]) {
                num_kept++;
                os_out_ << marker_->get_marker_str_extract(marker_index[i]) << "\n";
                if (fwrite(&af_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write allele frequency to [" + s_file_name_ + ".bin].");
                }

                if (fwrite(&beta_geno_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write beta_geno to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&beta_interaction_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write beta_interaction to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&se_geno_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write se_geno to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&se_interaction_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write se_interaction to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&cov_geno_interaction_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write cov_geno_interaction to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&score_geno_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write score_geno to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&score_interaction_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write score_interaction to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&score_[i], sizeof(float), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write score to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&p_geno_[i], sizeof(double), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write p_geno to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&p_interaction_[i], sizeof(double), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write p_interaction to [" + s_file_name_ + ".bin].");
                }
                if (fwrite(&pval_[i], sizeof(double), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write p to [" + s_file_name_ + ".bin].");
                }

                if (fwrite(&count_markers_[i], sizeof(uint32_t), num_write, b_out_) != num_write) {
                    LOGGER.e(0, "can't write N to [" + s_file_name_ + ".bin].");
                }
                if (has_info_) {
                    if (fwrite(&info_[i], sizeof(float), num_write, b_out_) != num_write) {
                        LOGGER.e(0, "can't write INFO score to [" + s_file_name_ + ".bin].");
                    }
                }
            }
        }
    } else {
        for (int i = 0; i != marker_count; i++) {
            if (is_valids[i]) {
                num_kept++;
                os_out_ << marker_->get_marker_str_extract(marker_index[i]) << "\t" << count_markers_[i]
                        << "\t" << af_[i] << "\t" << beta_geno_[i] << "\t" << beta_interaction_[i] << "\t" << se_geno_[i] << "\t" << se_interaction_[i] << "\t" << cov_geno_interaction_[i] << "\t" << score_geno_[i] << "\t" << score_interaction_[i] << "\t" << score_[i] << "\t" << p_geno_[i] << "\t" << p_interaction_[i] << "\t" << pval_[i];
                if (has_info_) {
                    os_out_ << "\t" << info_[i];
                }
                os_out_ << "\n";
            } else {
                if (b_out_res_all_) {
                    num_kept++;
                    os_out_ << marker_->get_marker_str_extract(marker_index[i]) << "\t" << count_markers_[i]
                            << "\t" << af_[i] << "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA";
                    if (has_info_) {
                        os_out_ << "\t" << info_[i];
                    }
                    os_out_ << "\n";
                }
            }
        }
    }

    num_marker_output_ += num_kept;
}

void FastFAM::calculate_fam(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {

    int marker_count = marker_index.size();
    std::vector<uint8_t> is_valids(marker_count);
    static thread_local GenoBufItem item;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        uint32_t cur_marker = marker_index[i];
        item.valid_ = false;
        item.extracted_marker_index_ = cur_marker;

        geno_->get_geno_double(genobuf, i, &item);

        af_[i] = (float)item.af_;
        count_markers_[i] = item.n_valid_n_;
        info_[i] = item.info_;
        is_valids[i] = item.valid_;
        if (!item.valid_) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> x_mat(item.geno_.data(), num_indi_);

        condition_covar_reg(x_mat);

        Eigen::VectorXd inverse_variance_genotype = inverse_variance_ * x_mat;
        double inverse_effect_information = 1.0 / inverse_variance_genotype.dot(x_mat);
        double genotype_inverse_variance_phenotype = inverse_variance_genotype.dot(pheno_vec_);

        double beta_estimate = inverse_effect_information * genotype_inverse_variance_phenotype;
        double se_estimate = sqrt(inverse_effect_information);
        double z_statistic = beta_estimate / se_estimate;

        beta_[i] = (float)beta_estimate; //* geno->RDev[cur_raw_marker];
        se_[i] = (float)se_estimate;
        pval_[i] = stat_lib::pchisqd1(z_statistic * z_statistic);
    }
    output_res(is_valids, marker_index);
}

void FastFAM::calculate_grammar(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    int marker_count = marker_index.size();
    std::vector<uint8_t> is_valids(marker_count);
    static thread_local GenoBufItem item;
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        uint32_t cur_marker = marker_index[i];
        item.valid_ = false;
        item.extracted_marker_index_ = cur_marker;
        geno_->get_geno_double(genobuf, i, &item);

        af_[i] = (float)item.af_;
        count_markers_[i] = item.n_valid_n_;
        info_[i] = item.info_;
        is_valids[i] = item.valid_;
        if (!item.valid_) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> xvec(item.geno_.data(), num_indi_);

        condition_covar_reg(xvec);

        double gtg = xvec.dot(xvec);
        double gt_vi_y = xvec.dot(inverse_variance_phenotype_scaled_);

        double beta_estimate = gt_vi_y / gtg;
        double chisq_statistic = beta_estimate * gt_vi_y * grammar_gamma_;
        double se_estimate = sqrt(beta_estimate * beta_estimate / chisq_statistic);

        beta_[i] = (float)beta_estimate; //* geno->RDev[cur_raw_marker];
        se_[i] = (float)se_estimate;
        pval_[i] = stat_lib::pchisqd1(chisq_statistic);
    }

    output_res(is_valids, marker_index);
}

void FastFAM::calculate_mixed_2df(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    // calculate residualized phenotype
    pheno_vec_ = variance_residual_saved_ * inverse_variance_phenotype_;
    // center residualized phenotype
    pheno_vec_ -= Eigen::VectorXd::Ones(pheno_vec_.size()) * (pheno_vec_.mean());

    calculate_gwa_2df(genobuf, marker_index);
}

void FastFAM::calculate_mixed_2df_sandwich(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    // calculate residualized phenotype
    pheno_vec_ = variance_residual_saved_ * inverse_variance_phenotype_;
    // center residualized phenotype
    pheno_vec_ -= Eigen::VectorXd::Ones(pheno_vec_.size()) * (pheno_vec_.mean());

    calculate_gwa_2df_sandwich(genobuf, marker_index);
}

void FastFAM::process_fam(std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> call_backs) {
    s_file_name_ = options_["out"];
    int buf_size = 23068672;
    os_buf_.resize(buf_size);
    os_out_.rdbuf()->pubsetbuf(&os_buf_[0], buf_size);
    if (options_.find("save_bin") == options_.end()) {
        b_save_bin_ = false;
        LOGGER << "fastGWA results will be saved in text format to [" << s_file_name_ << "]." << std::endl;
        os_out_.open(s_file_name_.c_str());
        std::vector<std::string> header = {"CHR", "SNP", "POS", "A1", "A2", "N", "AF1", "BETA", "SE", "P"};
        if (has_info_) header.emplace_back("INFO");
        if (b_binary_) {
            header = {"CHR", "SNP", "POS", "A1", "A2", "N", "AF1", "T", "SE_T", "P_noSPA", "BETA", "SE", "P", "CONVERGE"};
            if (has_info_) header.emplace_back("INFO");
        }
        if (has_envir_) {
            header = {"CHR", "SNP", "POS", "A1", "A2", "N", "AF1", "BETA_G", "BETA_G_by_E", "SE_G", "SE_G_by_E", "Cov_BETA_G_and_G_by_E", "chisq_G", "chisq_G_by_E", "chisq_2df", "P_G", "P_G_by_E", "P_2df"};
            if (has_info_) header.emplace_back("INFO");
        }
        std::string header_string = boost::algorithm::join(header, "\t");
        if (!os_out_.is_open()) {
            LOGGER.e(0, "can't open [" + s_file_name_ + "] to write.");
        }
        os_out_ << header_string << std::endl;
    } else {
        b_save_bin_ = true;
        LOGGER << "fastGWA results will be saved in binary format to [" << s_file_name_ << "(.snpinfo, .bin)]" << std::endl;
        os_out_.open((s_file_name_ + ".snpinfo").c_str());
        if (!os_out_.is_open()) {
            LOGGER.e(0, "can't open [" + s_file_name_ + ".snpinfo] to write.");
        }
        os_out_ << "CHR\tSNP\tPOS\tA1\tA2" << std::endl;
        b_out_ = fopen((s_file_name_ + ".bin").c_str(), "wb");
        if (b_out_ == nullptr) {
            LOGGER.e(0, "can't open [" + s_file_name_ + ".bin] to write.");
        }
    }

    if (options_.find("no_filter") == options_.end()) {
        b_out_res_all_ = false;
        double pre_af = geno_->get_maf();
        double pre_info = geno_->get_filter_info();
        double pre_miss = geno_->get_filter_miss();
        if (pre_af < 1e-10) {
            geno_->set_maf(0.0001);
            LOGGER << "  Filtering out variants with MAF < 0.0001, or customise it with --maf flag." << std::endl;
        }
        if (pre_miss < 1e-10) {
            geno_->set_filter_miss(0.9);
            LOGGER << "  Filtering out variants with missingness rate > 0.10, or customise it with --geno flag." << std::endl;
        }
    } else {
        b_out_res_all_ = true;
    }

    std::vector<uint32_t> extract_index(marker_->count_extract());
    std::iota(extract_index.begin(), extract_index.end(), 0);

    int n_marker = 1024;

    beta_ = new float[n_marker];
    se_ = new float[n_marker];
    pval_ = new double[n_marker];

    count_markers_ = new uint32_t[n_marker];
    af_ = new float[n_marker];
    info_ = new float[n_marker];

    num_marker_output_ = 0;

    bool b_center = true;
    if (b_binary_) {
        test_statistic_ = new float[n_marker];
        test_standard_error_ = new float[n_marker];
        padj_ = new double[n_marker];
        r_converge_ = new uint8_t[n_marker];
    }
    if (has_envir_) {
        beta_geno_ = new float[n_marker];
        beta_interaction_ = new float[n_marker];
        se_geno_ = new float[n_marker];
        se_interaction_ = new float[n_marker];
        cov_geno_interaction_ = new float[n_marker];
        score_geno_ = new float[n_marker];
        score_interaction_ = new float[n_marker];
        score_ = new float[n_marker];
        p_geno_ = new double[n_marker];
        p_interaction_ = new double[n_marker];
    }
    geno_->loop_double(extract_index, n_marker, true, b_center, false, false, call_backs);

    os_out_.flush();
    os_out_.close();
    if (b_out_) {
        fflush(b_out_);
        fclose(b_out_);
    }
    LOGGER << "Saved " << num_marker_output_ << " SNPs." << std::endl;

    delete[] beta_;
    delete[] se_;
    delete[] pval_;
    delete[] count_markers_;
    delete[] af_;
    delete[] info_;
    if (b_binary_) {
        delete[] padj_;
        delete[] r_converge_;
        delete[] test_statistic_;
        delete[] test_standard_error_;
    }
    if (has_envir_) {
        delete[] beta_geno_;
        delete[] beta_interaction_;
        delete[] se_geno_;
        delete[] se_interaction_;
        delete[] cov_geno_interaction_;
        delete[] score_geno_;
        delete[] score_interaction_;
        delete[] score_;
        delete[] p_geno_;
        delete[] p_interaction_;
    }
}

int FastFAM::register_option(std::map<std::string, std::vector<std::string>>& options_in) {
    int return_value = 0;
    // DEBUG: change to .fastFAM
    s_legacy_options_["out"] = options_in["out"][0] + ".fastGWA";

    // Check for genetic data dependency for all fastGWA options
    std::vector<std::string> fast_gwa_options = {"--fastGWA", "--fastGWA-mlm", "--fastGWA-mlm-binary",
                                                 "--fastGWA-mlm-exact", "--fastGWA-lr"};
    bool has_fast_gwa_option = false;
    for (const std::string& option : fast_gwa_options) {
        if (options_in.find(option) != options_in.end()) {
            has_fast_gwa_option = true;
            break;
        }
    }

    if (has_fast_gwa_option) {
        // Check if any genetic data file is provided
        std::vector<std::string> genetic_data_options = {"--bfile", "--bgen", "--mbgen", "--pfile", "--bpfile", "--mpfile", "--mbpfile", "--mbfile"};
        bool has_genetic_data = false;
        for (const std::string& option : genetic_data_options) {
            if (options_in.find(option) != options_in.end()) {
                has_genetic_data = true;
                break;
            }
        }
        if (!has_genetic_data) {
            LOGGER.e(0, "fastGWA requires genetic data to be specified (e.g., --bfile, --pfile, --bgen, etc.).");
        }

        // Check if phenotype file is provided (fastGWA almost always needs explicit --pheno)
        if (options_in.find("--pheno") == options_in.end()) {
            LOGGER.e(0, "fastGWA requires a phenotype file to be specified using --pheno.");
        }
    }

    std::string cur_flag = "--fastGWA";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_process_functions_.emplace_back("fast_fam");
        return_value++;
        options_in.erase(cur_flag);
        LOGGER.e(0, "obsoleted flag. Try --fastGWA-mlm or --fastGWA-mlm-exact.");
    }

    cur_flag = "--fastGWA-gram";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_process_functions_.emplace_back("fast_fam");
        s_legacy_options_["grammar"] = "true";
        return_value++;
        options_in.erase(cur_flag);
        LOGGER.e(0, "obsoleted flag. Try --fastGWA-mlm or --fastGWA-mlm-exact.");
    }

    cur_flag = "--grm-sparse";
    if (options_in.find(cur_flag) != options_in.end()) {
        if (options_in[cur_flag].size() == 1) {
            s_legacy_options_["grmsparse_file"] = options_in[cur_flag][0];
        } else {
            LOGGER.e(0, cur_flag + "can't deal with 0 or > 1 files.");
        }
        options_in.erase(cur_flag);
    }

    cur_flag = "--fastGWA-mlm";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_process_functions_.emplace_back("fast_fam");
        s_legacy_modes_.emplace_back(Mode::Grammar);
        s_legacy_options_["grammar"] = "true";
        if (s_legacy_options_.find("grmsparse_file") == s_legacy_options_.end()) {
            LOGGER.e(0, "--fastGWA-mlm only works with --grm-sparse.");
        }
        return_value++;
        options_in.erase(cur_flag);
    }

    cur_flag = "--fastGWA-mlm-binary";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_process_functions_.emplace_back("fast_fam");
        s_legacy_modes_.emplace_back(Mode::Binary);
        s_legacy_options_["binary"] = "true";
        if (s_legacy_options_.find("grmsparse_file") == s_legacy_options_.end()) {
            LOGGER.e(0, "--fastGWA-mlm-binary only works with --grm-sparse.");
        }
        return_value++;
        options_in.erase(cur_flag);
    }

    cur_flag = "--save-fastGWA-mlm-residual";
    if (options_in.find(cur_flag) != options_in.end()) {
        if (s_legacy_options_.find("grammar") == s_legacy_options_.end()) {
            LOGGER.e(0, cur_flag + " can only work with --fastGWA-mlm.");
        }
        s_legacy_options_["save_resi"] = "true";
        options_in.erase(cur_flag);
    }

    cur_flag = "--fastGWA-mlm-exact";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_process_functions_.emplace_back("fast_fam");
        s_legacy_modes_.emplace_back(Mode::Exact);
        if (s_legacy_options_.find("grmsparse_file") == s_legacy_options_.end()) {
            LOGGER.e(0, "--fastGWA-mlm-exact only works with --grm-sparse.");
        }
        return_value++;
        options_in.erase(cur_flag);
    }

    cur_flag = "--fastGWA-lr";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_process_functions_.emplace_back("fast_fam");
        s_legacy_modes_.emplace_back(Mode::LR);
        if (s_legacy_options_.find("grmsparse_file") != s_legacy_options_.end()) {
            LOGGER.e(0, "--fastGWA-lr is incompatible with --grm-sparse.");
        }
        return_value++;
        options_in.erase(cur_flag);
    }

    cur_flag = "--ge";
    if (options_in.find(cur_flag) != options_in.end()) {
        if (options_in[cur_flag].size() == 2) {
            s_legacy_options_["G"] = options_in[cur_flag][0];
            s_legacy_options_["E"] = options_in[cur_flag][1];
        } else {
            LOGGER.e(0, cur_flag + " can't handle more than 2 values.");
        }
        options_in.erase(cur_flag);
    }

    s_legacy_options_["inv_method"] = "ldlt";
    std::vector<std::string> flags = {"--cg", "--ldlt", "--llt", "--pardiso", "--tcg", "--lscg", "--inv-t1"};
    for (auto inv_method_flag : flags) {
        if (options_in.find(inv_method_flag) != options_in.end()) {
            boost::erase_all(inv_method_flag, "--");
            s_legacy_options_["inv_method"] = inv_method_flag;
            options_in.erase(inv_method_flag);
        }
    }

    s_legacy_options_["VgEstMethod"] = "REML";
    cur_flag = "--est-vg";
    if (options_in.find(cur_flag) != options_in.end()) {
        auto cur_option = options_in[cur_flag];
        if (cur_option.size() >= 1) {
            s_legacy_options_["VgEstMethod"] = cur_option[0];
        }
    }

    cur_flag = "--save-inv";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["save_inv"] = "yes";
        options_in.erase(cur_flag);
    }

    cur_flag = "--save-bin";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["save_bin"] = "yes";
    }

    cur_flag = "--no-marker";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["no_marker"] = "yes";
    }

    cur_flag = "--nofilter";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["no_filter"] = "yes";
    }

    cur_flag = "--c-inf";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["c-inf"] = "yes";
        options_in.erase(cur_flag);
    }

    cur_flag = "--c-inf-no-filter";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["c-inf-no-filter"] = "yes";
        options_in.erase(cur_flag);
    }

    cur_flag = "--load-inv";
    if (options_in.find(cur_flag) != options_in.end()) {
        if (options_in[cur_flag].size() == 1) {
            s_legacy_options_["inv_file"] = options_in[cur_flag][0];
        } else {
            LOGGER.e(0, "--load-inv can't load multiple files.");
        }
        options_in.erase(cur_flag);
    }

    cur_flag = "--model-only";
    bool model_only = false;
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["model_only"] = "yes";
        model_only = true;
        options_in.erase(cur_flag);
    }

    cur_flag = "--load-model";
    s_legacy_options_["model_file"] = "";
    if (options_in.find(cur_flag) != options_in.end()) {
        if (options_in[cur_flag].size() == 1) {
            s_legacy_options_["model_file"] = options_in[cur_flag][0];
            if (!check_file_readable(s_legacy_options_["model_file"] + ".mdl.id")) {
                LOGGER.e(0, "can't read " + s_legacy_options_["model_file"] + ".mdl.id.");
            }
            if (check_file_readable(s_legacy_options_["model_file"] + ".mdl.bin")) {
                s_legacy_process_functions_.emplace_back("fast_fam");
                s_legacy_modes_.emplace_back(Mode::LoadModel);
            } else if (check_file_readable(s_legacy_options_["model_file"] + ".mdl.bin2")) {
                s_legacy_process_functions_.emplace_back("fast_fam");
                s_legacy_modes_.emplace_back(Mode::LoadModel);
                s_legacy_options_["binary"] = "yes";
                s_legacy_model_bin2_ = true;
            } else {
                LOGGER.e(0, "can't read the model binary file.");
            }
            return_value++;
        } else {
            LOGGER.e(0, "--load-model can't load multiple files.");
        }
        options_in.erase(cur_flag);
    }

    if (model_only && s_legacy_options_["model_file"] != "") {
        LOGGER.e(0, "can't generate and load model at the same time.");
    }

    cur_flag = "--burden";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["regiontest"] = "burden";
    }

    cur_flag = "--set-list";
    if (options_in.find(cur_flag) != options_in.end()) {
        if (options_in[cur_flag].size() >= 1) {
            s_legacy_options_["geneset"] = options_in[cur_flag][0];
            if (!check_file_readable(s_legacy_options_["geneset"])) {
                LOGGER.e(0, "can't read " + s_legacy_options_["geneset"]);
            }
        }
    }

    if (s_legacy_options_.find("regiontest") != s_legacy_options_.end()) {
        if (s_legacy_options_.find("model_file") == s_legacy_options_.end()) {
            LOGGER.e(0, "set based test can only be applied to the 2nd step with the --load-model flag.");
        }
        if (s_legacy_options_.find("geneset") == s_legacy_options_.end()) {
            LOGGER.e(0, "set based test requires to load the set list by the --set-list flag.");
        }
    }

    cur_flag = "--save-pheno";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["save_pheno"] = "yes";
        options_in.erase(cur_flag);
    }

    cur_flag = "--joint-covar";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["adj_covar"] = "yes";
        options_in.erase(cur_flag);
    }

    cur_flag = "--force-gwa";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["force_gwa"] = "yes";
        options_in.erase(cur_flag);
    }

    // no contrain by default
    s_legacy_options_["no_constrain"] = "yes";
    cur_flag = "--gwa-no-constrain";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["no_constrain"] = "yes";
        options_in.erase(cur_flag);
    }

    cur_flag = "--reml-detail";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["reml_detail"] = "yes";
        options_in.erase(cur_flag);
    }

    cur_flag = "--h2-limit";
    if (options_in.find(cur_flag) != options_in.end()) {
        auto cur_option = options_in[cur_flag];
        if (cur_option.size() >= 1) {
            s_legacy_options_d_["h2_limit"] = stod(cur_option[0]);
        }
    } else {
        // default value 1.6
        s_legacy_options_d_["h2_limit"] = 1.6;
    }

    // random seed
    cur_flag = "--seed";
    if (options_in.find(cur_flag) != options_in.end()) {
        auto cur_option = options_in[cur_flag];
        if (cur_option.size() >= 1) {
            s_legacy_options_d_["seed"] = stod(cur_option[0]);
        }
    } else {
        s_legacy_options_d_["seed"] = 0;
    }

    cur_flag = "--rel-only";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["rel_only"] = "yes";
        options_in.erase(cur_flag);
    } else {
        s_legacy_options_["rel_only"] = "no";
    }

    cur_flag = "--cv-threshold";
    if (options_in.find(cur_flag) != options_in.end()) {
        auto cur_option = options_in[cur_flag];
        if (cur_option.size() >= 1) {
            s_legacy_options_d_["cv_threshold"] = stod(cur_option[0]);
        }
    } else {
        s_legacy_options_d_["cv_threshold"] = 0.1;
    }

    cur_flag = "--tao-start";
    if (options_in.find(cur_flag) != options_in.end()) {
        auto cur_option = options_in[cur_flag];
        if (cur_option.size() >= 1) {
            s_legacy_options_d_["tao_start"] = stod(cur_option[0]);
        }
    } else {
        s_legacy_options_d_["tao_start"] = 0.0;
    }

    cur_flag = "--optimal-rho";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["optimal-rho"] = "yes";
        options_in.erase(cur_flag);
    }

    cur_flag = "--envir";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["envir"] = "yes";
        options_in.erase(cur_flag);
    }

    cur_flag = "--noSandwich";
    if (options_in.find(cur_flag) != options_in.end()) {
        s_legacy_options_["noSandwich"] = "yes";
        options_in.erase(cur_flag);
    }

    cur_flag = "--grid-size";
    if (options_in.find(cur_flag) != options_in.end()) {
        auto cur_option = options_in[cur_flag];
        if (cur_option.size() >= 1) {
            s_legacy_options_d_["grid_size"] = stod(cur_option[0]);
        }
    } else {
        // default value 11
        s_legacy_options_d_["grid_size"] = 11;
    }

    return return_value;
}

FastFAM::Options FastFAM::legacy_options() {
    Options options;

    // Action mode: the first registered action flag decides the typed mode;
    // the legacy static process_main replays the registered action count over
    // the same converted options. A .mdl.bin2 detection stays constructor-time,
    // so it must not upgrade the mode here.
    if (!s_legacy_modes_.empty()) {
        options.mode_ = s_legacy_modes_.front();
    }
    if (options.mode_ != Mode::LoadModel && !s_legacy_model_bin2_ &&
        s_legacy_options_.find("binary") != s_legacy_options_.end()) {
        options.mode_ = Mode::Binary;
    }

    options.pheno_input_ = Pheno::legacy_options();
    options.marker_input_ = Marker::legacy_options();
    options.geno_input_ = Geno::legacy_options();
    options.covar_input_ = Covar::legacy_options();

    options.out_prefix_ = s_legacy_options_.at("out");
    if (s_legacy_options_.find("grmsparse_file") != s_legacy_options_.end()) {
        options.grm_sparse_prefix_ = s_legacy_options_.at("grmsparse_file");
    }
    if (s_legacy_options_.find("model_file") != s_legacy_options_.end()) {
        options.load_model_prefix_ = s_legacy_options_.at("model_file");
    }
    if (s_legacy_options_.find("inv_file") != s_legacy_options_.end()) {
        options.load_inv_prefix_ = s_legacy_options_.at("inv_file");
    }
    options.inverse_method_ = s_legacy_options_.at("inv_method");
    options.vg_estimator_ = s_legacy_options_.at("VgEstMethod");
    if (s_legacy_options_.find("G") != s_legacy_options_.end()) {
        // Parse exactly like the legacy constructor did: one std::stod on the
        // original flag string, kept as the double thereafter.
        options.has_fixed_ge_ = true;
        options.fixed_genetic_variance_ = std::stod(s_legacy_options_.at("G"));
        options.fixed_residual_variance_ = std::stod(s_legacy_options_.at("E"));
    }
    if (s_legacy_options_.find("envir") != s_legacy_options_.end()) {
        options.envir_ = true;
    }
    if (s_legacy_options_.find("model_only") != s_legacy_options_.end()) {
        options.model_only_ = true;
    }
    if (s_legacy_options_.find("save_inv") != s_legacy_options_.end()) {
        options.save_inverse_ = true;
    }
    if (s_legacy_options_.find("save_resi") != s_legacy_options_.end()) {
        options.save_residual_ = true;
    }
    if (s_legacy_options_.find("save_bin") != s_legacy_options_.end()) {
        options.save_binary_ = true;
    }
    if (s_legacy_options_.find("no_filter") != s_legacy_options_.end()) {
        options.no_filter_ = true;
    }
    if (s_legacy_options_.find("save_pheno") != s_legacy_options_.end()) {
        options.save_pheno_ = true;
    }
    if (s_legacy_options_.find("adj_covar") != s_legacy_options_.end()) {
        options.joint_covar_ = true;
    }
    if (s_legacy_options_.find("force_gwa") != s_legacy_options_.end()) {
        options.force_gwa_ = true;
    }
    if (s_legacy_options_.find("reml_detail") != s_legacy_options_.end()) {
        options.reml_detail_ = true;
    }
    if (s_legacy_options_.find("rel_only") != s_legacy_options_.end()) {
        options.rel_only_ = s_legacy_options_.at("rel_only") == "yes";
    }
    if (s_legacy_options_.find("optimal-rho") != s_legacy_options_.end()) {
        options.optimal_rho_ = true;
    }
    if (s_legacy_options_.find("noSandwich") != s_legacy_options_.end()) {
        options.no_sandwich_ = true;
    }
    if (s_legacy_options_.find("c-inf") != s_legacy_options_.end()) {
        options.c_inf_ = true;
    }
    if (s_legacy_options_.find("c-inf-no-filter") != s_legacy_options_.end()) {
        options.c_inf_no_filter_ = true;
    }
    if (s_legacy_options_.find("regiontest") != s_legacy_options_.end()) {
        options.burden_test_ = true;
    }
    if (s_legacy_options_.find("geneset") != s_legacy_options_.end()) {
        options.set_list_ = s_legacy_options_.at("geneset");
    }

    // Doubles are copied bit-for-bit from the registration state; no string
    // formatting intervenes between parsing and the analysis.
    if (s_legacy_options_d_.find("h2_limit") != s_legacy_options_d_.end()) {
        options.h2_limit_ = s_legacy_options_d_.at("h2_limit");
    }
    if (s_legacy_options_d_.find("seed") != s_legacy_options_d_.end()) {
        options.seed_ = s_legacy_options_d_.at("seed");
    }
    if (s_legacy_options_d_.find("cv_threshold") != s_legacy_options_d_.end()) {
        options.cv_threshold_ = s_legacy_options_d_.at("cv_threshold");
    }
    if (s_legacy_options_d_.find("tao_start") != s_legacy_options_d_.end()) {
        options.tao_start_ = s_legacy_options_d_.at("tao_start");
    }
    if (s_legacy_options_d_.find("grid_size") != s_legacy_options_d_.end()) {
        options.grid_size_ = s_legacy_options_d_.at("grid_size");
    }

    return options;
}

void FastFAM::process_main() {
    Options options = legacy_options();
    // Every registered action entry ran against the same accumulated options
    // state, so replay the registered action count over the typed options.
    const int num_actions = static_cast<int>(std::count(s_legacy_process_functions_.begin(), s_legacy_process_functions_.end(), "fast_fam"));
    for (int action = 0; action < num_actions; action++) {
        process_main(options);
    }
}

void FastFAM::process_main(const Options& options) {
    if (options.mode_ == Mode::None) {
        return;
    }
    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> call_backs;
    FastFAM ffam(options);
    // Model loading may raise model-embedded flags (sparse GRM, grammar, envir)
    // on the instance view; the choice below reads that runtime state.
    if (ffam.options_.find("save_inv") != ffam.options_.end()) {
        LOGGER.i(0, "Use --load-inv to load the V inverse file for fastGWA");
        return;
    }
    if (ffam.options_.find("model_only") != ffam.options_.end()) {
        LOGGER.i(0, "Use \"--load-model " + ffam.options_["out"] + "\" to load the model file for further analysis.");
        LOGGER << "Note: the sample IDs (FID IID) in the model file must also present in the genotype file for further association step." << std::endl;
        return;
    }
    bool b_binary = ffam.options_.find("binary") != ffam.options_.end();
    if (ffam.options_.find("grmsparse_file") != ffam.options_.end() && ffam.fam_flag_) {
        if (ffam.options_.find("envir") != ffam.options_.end()) {
            if (ffam.options_.find("noSandwich") != ffam.options_.end()) {
                LOGGER.i(0, "\nPerforming fastGWA-GE mixed model association analysis using model-based variance estimator...");
                call_backs.emplace_back(std::bind(&FastFAM::calculate_mixed_2df, &ffam, std::placeholders::_1, std::placeholders::_2));
            } else {
                LOGGER.i(0, "\nPerforming fastGWA-GE mixed model association analysis using model-robust (sandwich) variance estimator...");
                call_backs.emplace_back(std::bind(&FastFAM::calculate_mixed_2df_sandwich, &ffam, std::placeholders::_1, std::placeholders::_2));
            }
        } else {
            if (b_binary) {
                LOGGER.i(0, "\nPerforming fastGWA generalized linear mixed model association analysis...");
                call_backs.emplace_back(std::bind(&FastFAM::calculate_spa, &ffam, std::placeholders::_1, std::placeholders::_2));
            } else {
                if (ffam.options_.find("grammar") == ffam.options_.end()) {
                    LOGGER.i(0, "\nPerforming fastGWA mixed model association analysis (exact test)...");
                    call_backs.emplace_back(std::bind(&FastFAM::calculate_fam, &ffam, std::placeholders::_1, std::placeholders::_2));
                } else {
                    LOGGER.i(0, "\nPerforming fastGWA mixed model association analysis...");
                    call_backs.emplace_back(std::bind(&FastFAM::calculate_grammar, &ffam, std::placeholders::_1, std::placeholders::_2));
                }
            }
        }
    } else {
        if (ffam.options_.find("envir") != ffam.options_.end()) {
            if (ffam.options_.find("noSandwich") != ffam.options_.end()) {
                LOGGER.i(0, "\nPerforming fastGWA-GE linear regression analysis using model-based variance estimator...");
                call_backs.emplace_back(std::bind(&FastFAM::calculate_gwa_2df, &ffam, std::placeholders::_1, std::placeholders::_2));
            } else {
                LOGGER.i(0, "\nPerforming fastGWA-GE linear regression analysis using model-robust (sandwich) variance estimator...");
                call_backs.emplace_back(std::bind(&FastFAM::calculate_gwa_2df_sandwich, &ffam, std::placeholders::_1, std::placeholders::_2));
            }
        } else {
            LOGGER.i(0, "\nPerforming fastGWA linear regression analysis...");
            call_backs.emplace_back(std::bind(&FastFAM::calculate_gwa, &ffam, std::placeholders::_1, std::placeholders::_2));
        }
    }
    if (ffam.options_.find("regiontest") != ffam.options_.end()) {
        ffam.process_fam_reg();
    } else {
        ffam.process_fam(call_backs);
    }
}

void FastFAM::process_fam_reg() {
    if (options_.find("geneset") == options_.end()) {
        LOGGER.e(0, "can't find the region set. Plese specify it by the --set-list flag.");
    }
    s_file_name_ = options_["out"];

    LOGGER << "fastGWA-BB results will be saved in text format to [" << s_file_name_ << "]." << std::endl;
    os_out_.open(s_file_name_.c_str());
    std::vector<std::string> header = {"GENE", "START", "END", "VAR_N", "MAF_MEAN", "BETA", "SE", "P"};
    if (b_binary_) {
        header = {"GENE", "START", "END", "VAR_N", "MAF_MEAN", "T", "SE_T", "P_noSPA", "BETA", "SE", "P", "CONVERGE"};
    }
    std::string header_string = boost::algorithm::join(header, "\t");
    if (!os_out_.is_open()) {
        LOGGER.e(0, "can't open [" + s_file_name_ + "] to write.");
    }
    os_out_ << header_string << std::endl;

    std::string gfile = options_["geneset"];
    LOGGER.i(0, "Reading gene list file from [" + gfile + "]...");
    std::vector<std::pair<std::string, std::vector<uint32_t>>> genelist = marker_->read_gene(gfile);
    int num_gene_block = genelist.size();
    if (num_gene_block == 0) {
        LOGGER.e(0, "can't find a valid gene in the genotype file.");
    } else {
        LOGGER << "Processing " << num_gene_block << " genes by " << options_["regiontest"] << " test..." << std::endl;
    }

    double pre_miss = geno_->get_filter_miss();
    if (pre_miss < 1e-10) {
        geno_->set_filter_miss(0.9);
        LOGGER << "  Filtering out variants with missingness rate > 0.10, or customise it with --geno flag." << std::endl;
    }

    //
    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> calls;
    calls.emplace_back(std::bind(&FastFAM::get_x, this, std::placeholders::_1, std::placeholders::_2));
    int n_marker = 100;

    LOGGER.ts("LOOP_SET_TOT");

    for (int i = 0; i < num_gene_block; i++) {
        std::string genename = genelist[i].first;
        std::vector<uint32_t>& glist = genelist[i].second;
        int cur_num_marker = glist.size();
        g_af_.resize(cur_num_marker);
        g_x_.resize(num_indi_, cur_num_marker);
        b_valids_.resize(cur_num_marker);
        g_n_.resize(cur_num_marker);
        num_gene_index_ = 0;
        geno_->loop_double(glist, n_marker, true, false, false, false, calls, false);

        int move_seg = 0;
        std::vector<uint32_t> kept_index;
        for (int j = 0; j < cur_num_marker; j++) {
            if (!b_valids_[j]) {
                move_seg++;
            } else {
                if (move_seg != 0) {
                    g_x_.col(j - move_seg) = g_x_.col(j);
                    g_af_[j - move_seg] = g_af_(j);
                    g_n_[j - move_seg] = g_n_(j);
                }
                kept_index.push_back(glist[j]);
            }
        }
        int n_valid_marker = cur_num_marker - move_seg;
        if (n_valid_marker == 0) {
            continue;
        }
        g_af_.conservativeResize(n_valid_marker);
        g_x_.conservativeResize(num_indi_, n_valid_marker);
        g_n_.conservativeResize(n_valid_marker);

        std::vector<bool> b_flip(n_valid_marker, false);
        for (int j = 0; j < n_valid_marker; j++) {
            if (g_af_(j) > 0.5) {
                double flipped_frequency = 1.0 - g_af_(j);
                g_af_(j) = flipped_frequency;
                g_x_.col(j) = -g_x_.col(j).array() + 2.0;
                b_flip[j] = true;
            }
        }

        Eigen::VectorXd weight = stat_lib::weight_beta_maf(g_af_, 1, 25);
        SpMat weights(n_valid_marker, n_valid_marker);
        weights.setIdentity();
        weights.diagonal() = weight;

        Eigen::MatrixXd gw = g_x_ * weights;

        Eigen::VectorXd gw1 = gw * Eigen::MatrixXd::Ones(n_valid_marker, 1);
        Eigen::VectorXd gw2 = gw1;
        if (b_precise_covar_) {
            condition_covar_bin_reg(gw1);
        } else {
            gw1 = gw1.array() - gw1.mean();
        }
        double var_snp = std::sqrt(gw1.dot(d_wp_.cwiseProduct(gw1)) * grammar_gamma_);
        SPARes res;
        res.score_ = gw1.dot(pheno_vec_mu_);
        double chisq = std::abs(res.score_) / var_snp;
        res.pval_ = stat_lib::pchisqd1(chisq * chisq);

        res.b_converge_ = true;
        if (chisq < spa_cut_off_) {
            res.adjusted_pvalue_ = res.pval_;
        } else {
            std::vector<uint32_t> index0;
            index0.reserve(num_indi_);
            double thresh = 1e-6;
            for (uint32_t sample_index = 0; sample_index < num_indi_; sample_index++) {
                if (gw2[sample_index] > thresh) {
                    index0.push_back(sample_index);
                }
            }

            if (!b_precise_covar_) condition_covar_bin_reg(gw1);
            double dot_product = gw1.dot(pheno_vec_);
            double qinv = dot_product - res.score_ - res.score_;
            SPA spa(mu_, dot_product, qinv, gw1, index0);
            spa.saddle_prob(&res);
        }

        int convergence_code = (int)res.b_converge_;
        double beta_estimate = res.score_ / (var_snp * var_snp);
        double standard_error = std::abs(beta_estimate) / sqrt(stat_lib::qchisqd1(res.adjusted_pvalue_));

        os_out_ << genename << "\t" << g_af_.size() << "\t" << g_af_.mean() << "\t"
                << res.score_ << "\t" << var_snp << "\t" << res.pval_ << "\t"
                << beta_estimate << "\t" << standard_error << "\t" << res.adjusted_pvalue_ << "\t" << convergence_code << std::endl;

        int cur_n_gene = i + 1;
        if (cur_n_gene % 2000 == 0) {
            float elapse_time = LOGGER.tp("LOOP_SET_TOT");
            float finished_percent = (float)cur_n_gene / num_gene_block;
            float remain_time = (1.0 / finished_percent - 1) * elapse_time / 60;

            std::ostringstream ss;
            ss << std::fixed << std::setprecision(1) << "proceeded " << cur_n_gene << " genes. Estimated time remaining " << remain_time << " min";

            LOGGER.i(1, ss.str());
        }
    }
    os_out_.close();

    std::ostringstream ss;
    ss << std::fixed << std::setprecision(1) << "All " << num_gene_block << " genes finished in " << LOGGER.tp("LOOP_SET_TOT") << " sec";
    LOGGER.i(0, ss.str());
}

void FastFAM::get_x(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    int marker_count = marker_index.size();
    std::vector<uint8_t> is_valids(marker_count);
    GenoBufItem item{};
    for (int i = 0; i < marker_count; i++) {
        int index_cur_marker = num_gene_index_ + i;
        uint32_t cur_marker = marker_index[i];
        item.valid_ = false;
        item.extracted_marker_index_ = cur_marker;
        geno_->get_geno_double(genobuf, i, &item);

        b_valids_[index_cur_marker] = item.valid_;
        if (item.valid_) {
            Eigen::Map<Eigen::VectorXd> xvec(item.geno_.data(), num_indi_);
            g_x_.col(index_cur_marker) = xvec;
            g_af_[index_cur_marker] = item.af_;
            g_n_[index_cur_marker] = item.n_valid_n_;
        }
    }
    num_gene_index_ += marker_count;
}

bool FastFAM::covar_glm(const Eigen::VectorXd& pheno_vec, const Eigen::MatrixXd& covar, Eigen::Ref<Eigen::VectorXd> fixed_effects, int max_iter, double thresh) {
    bool b_converge = false;
    int cur_iter = 0;

    while (cur_iter < max_iter) {
        Eigen::VectorXd theta = covar * fixed_effects;
        Eigen::VectorXd theta_exp = theta.array().exp();

        Eigen::VectorXd mu = theta_exp.array() / (theta_exp.array() + 1);
        Eigen::VectorXd diags = mu.array() * (-mu.array() + 1);

        // covar.transpose().array().colwise() * diags.array()
        Eigen::MatrixXd xt_wx = covar.transpose() * diags.asDiagonal() * covar;
        Eigen::VectorXd comp2 = covar.transpose() * (pheno_vec - mu);
        auto xt_wx_solver = xt_wx.colPivHouseholderQr();
        if (!xt_wx_solver.isInvertible()) {
            LOGGER.e(0, "XtWX is not invertible.");
        }
        Eigen::VectorXd comp1_2 = xt_wx_solver.solve(comp2);

        Eigen::VectorXd new_beta = fixed_effects + comp1_2;
        Eigen::VectorXd m_change = (fixed_effects - new_beta).array().abs() / (fixed_effects + new_beta).array().abs();
        double cur_thresh = m_change.maxCoeff();
        fixed_effects = new_beta;
        if (cur_thresh < thresh) {
            b_converge = true;
            break;
        }
    }
    return b_converge;
}

double var_vector(const Eigen::Ref<Eigen::VectorXd> vec) {
    Eigen::VectorXd vec_mean = vec.array() - vec.mean();
    return (vec_mean.dot(vec_mean) / (vec.size() - 1));
}

double FastFAM::bin_log_l(double cur_tao, const SpMat& fam, const SpMat& weight_matrix, const Eigen::Ref<Eigen::VectorXd> response, const Eigen::Ref<Eigen::MatrixXd> design_matrix) {
    SpMat covariance_matrix = weight_matrix + cur_tao * fam;
    Eigen::SimplicialLDLT<SpMat> v_ldlt_solver;
    v_ldlt_solver.compute(covariance_matrix);
    if (v_ldlt_solver.info() != Eigen::Success) {
        LOGGER.e(0, "the V matrix is not invertible.");
    }

    Eigen::MatrixXd solved_covariates = v_ldlt_solver.solve(design_matrix); // n*c
    if (v_ldlt_solver.info() != Eigen::Success) {
        LOGGER.e(0, "the ViX matrix is not invertible.");
    }

    Eigen::VectorXd diagonal = v_ldlt_solver.vectorD();
    double logdet_v = diagonal.array().log().sum();

    auto xt_vx_solver = (design_matrix.transpose() * solved_covariates).colPivHouseholderQr();
    if (!xt_vx_solver.isInvertible()) {
        LOGGER.e(0, "the XtViX matrix is not invertible.");
    }
    double logdet_xt_vx = xt_vx_solver.logAbsDeterminant();

    Eigen::MatrixXd coefficient_estimator = xt_vx_solver.solve(solved_covariates.transpose()); // c*n
    Eigen::VectorXd py = v_ldlt_solver.solve(response) - solved_covariates * (coefficient_estimator * response);

    return (-0.5 * (logdet_v + logdet_xt_vx + response.dot(py)));
}

bool FastFAM::bin_grid_reml(const SpMat& fam, Eigen::Ref<Eigen::VectorXd> fixed_effects, int max_iter, double threshold) {
    LOGGER << "Performing GLM to get the starting values of beta for the covariates..." << std::endl;
    if (!covar_glm(pheno_vec_, covar_, fixed_effects, max_iter, threshold)) {
        LOGGER.w(0, "GLM didn't converge.");
    }
    LOGGER << "GLM finished, fixed effects: " << fixed_effects.transpose() << std::endl;

    SpMat weight_matrix(num_indi_, num_indi_);
    weight_matrix.setIdentity();

    // init first run
    Eigen::VectorXd xa_b = covar_ * fixed_effects;
    Eigen::VectorXd xa_b_exp = xa_b.array().exp();
    mu_ = xa_b_exp.array() / (xa_b_exp.array() + 1);
    Eigen::VectorXd inverse_binomial_variance = 1.0 / (mu_.array() * (-mu_.array() + 1));
    // working vector
    Eigen::VectorXd working_response = xa_b.array() + inverse_binomial_variance.array() * (pheno_vec_ - mu_).array();
    LOGGER << "Initial Var(Y): " << var_vector(working_response) << std::endl;

    double cur_tao = options_d_["tao_start"] * var_vector(working_response);

    {
        // test the tao val

        weight_matrix.diagonal() = inverse_binomial_variance;
        SpMat covariance_matrix = weight_matrix + cur_tao * fam;
        solver_v_.compute(covariance_matrix);

        if (solver_v_.info() != Eigen::Success) {
            LOGGER.e(0, "can't invert the V matrix!");
        }

        inverse_variance_covariates_ = solver_v_.solve(covar_); // n*c

        auto xt_vx_solver = (covar_.transpose() * inverse_variance_covariates_).colPivHouseholderQr();
        if (!xt_vx_solver.isInvertible()) {
            LOGGER.e(0, "the XtViX matrix is not invertible.");
        }

        fixed_effect_estimator_ = xt_vx_solver.solve(inverse_variance_covariates_.transpose()); // c*n
        Eigen::VectorXd inverse_variance_working_response = solver_v_.solve(working_response);

        fixed_effects = fixed_effect_estimator_ * working_response;
        xa_b = working_response.array() - inverse_binomial_variance.array() * (inverse_variance_working_response - inverse_variance_covariates_ * fixed_effects).array();
        xa_b_exp = xa_b.array().exp();
        mu_ = xa_b_exp.array() / (xa_b_exp.array() + 1);
        inverse_binomial_variance = 1.0 / (mu_.array() * (-mu_.array() + 1));
        working_response = xa_b.array() + inverse_binomial_variance.array() * (pheno_vec_ - mu_).array();

        LOGGER << "Initializing with tao: " << cur_tao << ", Var(Y): " << var_vector(working_response) << cur_tao << ", fixed effects: " << fixed_effects.transpose() << "." << std::endl;
    }

    bool b_reml = false;
    std::ofstream out;
    if (options_.find("reml_detail") != options_.end()) {
        b_reml = true;
        out.open(options_["out"] + ".reml");
        if (!out) {
            LOGGER.e(0, "failed to open the " + options_["out"] + ".reml.");
        }

        out << std::setprecision(std::numeric_limits<double>::digits10);
        out << "index\tlogL\tVg\tVe" << std::endl;
    }

    int cur_iter = 0;
    bool b_converge = false;
    double tol = 5e-5;
    double ab_tol = 1e-6;
    int num_ab_tol = 0;
    std::vector<int> trails_full = {801, 16, 16, 16, 16, 16, 16};
    std::vector<int> trails_half = {201, 16, 16, 16, 16, 16, 16};
    std::vector<int> trails_fine = {51, 16, 16, 16, 16, 16, 16};
    double cut_thresh = 0.1;
    int num_full_grid = 3;
    std::vector<double> his_tao(max_iter);
    double start_tao, end_tao;
    std::vector<int> trails;
    while (cur_iter < max_iter && (!b_converge) && num_ab_tol < 5) {
        LOGGER << "------------------------------------" << std::endl;
        double pre_tao = cur_tao;
        Eigen::VectorXd previous_fixed_effects = fixed_effects;
        weight_matrix.diagonal() = inverse_binomial_variance;

        double var_y = var_vector(working_response);
        if (cur_iter == 0) {
            trails = trails_full;
            start_tao = 0;
            end_tao = var_y * 1.01;
            LOGGER << "Fine tuning within " << start_tao << " ~ " << end_tao << " with " << trails[0] << " steps." << std::endl;
        } else if (cur_iter > 0 & cur_iter < num_full_grid) {
            trails = trails_half;
            start_tao = 0;
            end_tao = pre_tao * 10;
            if (end_tao > var_y) {
                end_tao = var_y * 1.01;
            }
            // make sure don't sacrafice the precision
            int num_steps = (int)((end_tao / var_y) * trails_full[0]);
            if (num_steps > trails[0]) {
                trails[0] = num_steps;
            }
            LOGGER << "Fine tuning within " << start_tao << " ~ " << end_tao << " with " << trails[0] << " steps." << std::endl;
        } else if (cur_iter == num_full_grid) {
            trails = trails_fine;
            double sum = 0;
            double max_tao = 0, min_tao = 10000000;
            for (int i = 0; i < num_full_grid; i++) {
                double history_tao = his_tao[i];
                sum += history_tao;
                if (max_tao < history_tao) max_tao = history_tao;
                if (min_tao > history_tao) min_tao = history_tao;
            }
            double mean_tao = sum / num_full_grid;
            if (mean_tao > cut_thresh) {
                start_tao = 0.8 * min_tao;
                end_tao = 1.2 * max_tao;
            } else {
                start_tao = 0;
                end_tao = 1.2 * max_tao;
            }
            LOGGER << "Mean tao in first 3 iterations: " << mean_tao << ". Fine tuning within " << start_tao << " ~ " << end_tao << " ." << std::endl;
        } else if (cur_iter > 2 * num_full_grid) {
            double sum = 0;
            double max_tao = 0, min_tao = 10000000;
            for (int i = cur_iter - num_full_grid; i < cur_iter; i++) {
                double history_tao = his_tao[i];
                sum += history_tao;
                if (max_tao < history_tao) max_tao = history_tao;
                if (min_tao > history_tao) min_tao = history_tao;
            }
            double mean_tao = sum / num_full_grid;
            if (mean_tao > cut_thresh) {
                start_tao = 0.8 * min_tao;
                end_tao = 1.2 * max_tao;
            } else {
                start_tao = 0;
                end_tao = 1.2 * max_tao;
            }
            LOGGER << "Mean tao in past 3 iterations: " << mean_tao << ". Fine tuning within " << start_tao << " ~ " << end_tao << " .\n"
                   << std::endl;
        }
        double end_log_likelihood = 0;
        std::vector<bool> b_end_nan(trails.size());
        std::vector<double> starts(trails.size());
        std::vector<double> ends(trails.size());
        std::vector<double> steps(trails.size());

        double start = start_tao;
        double end = end_tao;

        for (std::size_t iter = 0; iter < trails.size(); iter++) {
            int n_trails = trails[iter];
            double step = (end - start) / (n_trails - 1);
            std::vector<double> varcomps(n_trails);
            std::vector<double> log_ls(n_trails);

            #pragma omp parallel for
            for (int i = 0; i < n_trails; i++) {
                double tao_value = start + i * step;
                varcomps[i] = tao_value;
                log_ls[i] = bin_log_l(tao_value, fam, weight_matrix, working_response, covar_);
            }

            double max_log_likelihood = -1e300;
            double max_varcomp = 0;

            int max_index = 0;
            for (int i = 0; i < n_trails; i++) {
                double log_l = log_ls[i];
                if (log_l > max_log_likelihood) {
                    max_log_likelihood = log_l;
                    max_varcomp = varcomps[i];
                    max_index = i;
                }
            }
            if (max_index == 0) {
                start = varcomps[max_index];
                end = varcomps[max_index + 1];
                end_log_likelihood = log_ls[max_index + 1];
            } else if (max_index == n_trails - 1) {
                start = varcomps[max_index - 1];
                end = varcomps[max_index];
                end_log_likelihood = log_ls[max_index];
            } else {
                start = varcomps[max_index - 1];
                end = varcomps[max_index + 1];
                end_log_likelihood = log_ls[max_index + 1];
            }

            if (b_reml) {
                for (std::size_t i = 0; i < log_ls.size(); i++) {
                    out << i << "\t" << log_ls[i] << "\t" << varcomps[i] << std::endl;
                }
                out << "----------------------------" << std::endl;
            }

            if (!std::isfinite(end_log_likelihood)) {
                b_end_nan[iter] = true;
            } else {
                b_end_nan[iter] = false;
            }
            starts[iter] = start;
            ends[iter] = end;
            steps[iter] = step;

            LOGGER << "Iteration " << iter + 1 << ", step size: " << step << ", logL: " << max_log_likelihood
                   << ". Tao: " << max_varcomp
                   << ", searching range: " << start << " to " << end << std::endl;
            if (b_reml) {
                LOGGER << "\n"
                       << "Upper boundary detail: " << std::endl;
                LOGGER << "  " << "iter\tstep\tstart\tend\tendNAN" << std::endl;
                LOGGER << std::boolalpha;
                for (std::size_t detail_iter = 0; detail_iter < trails.size(); detail_iter++) {
                    LOGGER << "  " << detail_iter << "\t" << steps[detail_iter] << "\t" << starts[detail_iter] << "\t" << ends[detail_iter] << "\t" << b_end_nan[detail_iter] << std::endl;
                }
                LOGGER << std::endl;
            }
        }
        cur_tao = (start + end) / 2.0;
        his_tao[cur_iter] = cur_tao;
        if (cur_tao < ab_tol) {
            num_ab_tol++;
        } else {
            num_ab_tol = 0;
        }
        SpMat covariance_matrix = weight_matrix + cur_tao * fam;
        solver_v_.compute(covariance_matrix);

        if (solver_v_.info() != Eigen::Success) {
            LOGGER.e(0, "can't invert the V matrix.");
        }

        inverse_variance_covariates_ = solver_v_.solve(covar_); // n*c

        auto xt_vx_solver = (covar_.transpose() * inverse_variance_covariates_).colPivHouseholderQr();
        if (!xt_vx_solver.isInvertible()) {
            LOGGER.e(0, "XtViX is not invertible.");
        }

        fixed_effect_estimator_ = xt_vx_solver.solve(inverse_variance_covariates_.transpose()); // c*n
        Eigen::VectorXd inverse_variance_working_response = solver_v_.solve(working_response);

        fixed_effects = fixed_effect_estimator_ * working_response;
        xa_b = working_response.array() - inverse_binomial_variance.array() * (inverse_variance_working_response - inverse_variance_covariates_ * fixed_effects).array();
        xa_b_exp = xa_b.array().exp();
        mu_ = xa_b_exp.array() / (xa_b_exp.array() + 1);
        inverse_binomial_variance = 1.0 / (mu_.array() * (-mu_.array() + 1));
        working_response = xa_b.array() + inverse_binomial_variance.array() * (pheno_vec_ - mu_).array();

        LOGGER << "Iter " << cur_iter << ", tao: " << cur_tao << ", Var(Y): " << var_vector(working_response) << ", fixed effects: " << fixed_effects.transpose() << "." << std::endl;

        double thresh = ((fixed_effects - previous_fixed_effects).array().abs() / (fixed_effects.array().abs() + previous_fixed_effects.array().abs() + tol)).maxCoeff();
        thresh = std::max(thresh, std::abs((cur_tao - pre_tao) / (cur_tao + pre_tao + tol)));
        if (thresh < tol) {
            b_converge = true;
            break;
        }

        cur_iter++;
    }

    if (b_reml) {
        out.close();
    }

    if (!b_converge) {
        if (num_ab_tol >= 5) {
            LOGGER << "fastGWA-BB-REML stopped at a very small tao value." << std::endl;
        } else {
            LOGGER.w(0, "fastGWA-BB-REML did not converge, although the results are reliable in most cases.");
        }
    } else {
        LOGGER << "fastGWA-BB-REML converged." << std::endl;
    }
    // for analysis
    weight_matrix.diagonal() = 1.0 / inverse_binomial_variance.array();
    Eigen::MatrixXd xt_w = covar_.transpose() * weight_matrix;
    Eigen::MatrixXd xt_wx = xt_w * covar_;
    auto t_solver = xt_wx.colPivHouseholderQr();
    if (!t_solver.isInvertible()) {
        LOGGER.e(0, "XtWX is not invertible.");
    }
    covariate_pseudo_inverse_ = t_solver.solve(xt_w);

    // for
    weight_matrix.diagonal() = inverse_binomial_variance;
    SpMat covariance_matrix = weight_matrix + cur_tao * fam;
    solver_v_.compute(covariance_matrix);

    tao_val_ = cur_tao;

    if (solver_v_.info() != Eigen::Success) {
        LOGGER.e(0, "can't invert the V matrix.");
    }

    inverse_variance_covariates_ = solver_v_.solve(covar_); // n*c

    auto xt_vx_solver = (covar_.transpose() * inverse_variance_covariates_).colPivHouseholderQr();
    if (!xt_vx_solver.isInvertible()) {
        LOGGER.e(0, "XtViX is not invertible.");
    }

    fixed_effect_estimator_ = xt_vx_solver.solve(inverse_variance_covariates_.transpose()); // c*n

    return b_converge;
}

void FastFAM::init_var() {
    numi_indi_ = num_indi_;
    pheno_vec_mu_ = pheno_vec_ - mu_;

    d_wp_ = mu_.array() * (-mu_.array() + 1);

    if (spa_cut_off_ < 0.1) {
        spa_cut_off_ = 0.1;
    }
}

void FastFAM::init_binary(const SpMat& fam) {

    num_covar_ = covar_.cols();

    Eigen::VectorXd fixed_effects = Eigen::VectorXd::Zero(covar_.cols());
    double thresh = 1e-6;
    int max_iter = 200;

    LOGGER.ts("binREML");
    bin_grid_reml(fam, fixed_effects, max_iter, thresh);
    LOGGER << "fastGWA-BB-REML finished in " << LOGGER.tp("binREML") << " seconds." << std::endl;

    init_var();

    if (!b_glmm_exact_) {
        est_bin_gamma();
    }

    if (options_.find("model_only") != options_.end()) {
        LOGGER << "Saving fastGWA-BB model information..." << std::endl;
        std::string id_file = options_["out"] + ".mdl.id";
        std::ofstream inv_id(id_file.c_str());
        if (!inv_id) LOGGER.e(0, "failed to write " + options_["out"] + ".grm.id");
        std::vector<std::string> ids = pheno_->get_id(0, num_indi_ - 1, "\t");
        for (auto& t_id : ids) {
            inv_id << t_id << "\n";
        }
        inv_id.close();
        LOGGER << "Sample information have been saved to [" << id_file << "]." << std::endl;

        char magic[5];
        magic[0] = 'f';
        magic[1] = 'G';
        magic[2] = 'L';
        magic[3] = 'M';
        magic[4] = '\0';

        std::string bin_file = options_["out"] + ".mdl.bin2";
        FILE* p_file = fopen(bin_file.c_str(), "wb");
        // TODO check the output
        fwrite(magic, 5, sizeof(char), p_file);
        fwrite(&num_indi_, 1, sizeof(uint32_t), p_file);
        uint32_t col_covar = covar_.cols();
        fwrite(&col_covar, 1, sizeof(uint32_t), p_file);
        fwrite(&b_precise_covar_, 1, sizeof(bool), p_file);

        fwrite(&tao_val_, 1, sizeof(double), p_file);
        fwrite(&grammar_gamma_, 1, sizeof(double), p_file);
        fwrite(mu_.data(), mu_.size(), sizeof(double), p_file);
        fwrite(pheno_vec_.data(), pheno_vec_.size(), sizeof(double), p_file);
        fwrite(covar_.data(), covar_.rows() * covar_.cols(), sizeof(double), p_file);
        fwrite(covariate_pseudo_inverse_.data(), covariate_pseudo_inverse_.rows() * covariate_pseudo_inverse_.cols(), sizeof(double), p_file);
        fclose(p_file);
        LOGGER << "Data for model have been saved to [" << bin_file << "]." << std::endl;
    }
    inverse_variance_covariates_.resize(0, 0);
    fixed_effect_estimator_.resize(0, 0);
}

void FastFAM::bin_grammar_func(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    int n_marker = marker_index.size();
    static thread_local GenoBufItem item;

    if (options_.find("save_bin") != options_.end()) {
        #pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < n_marker; i++) {
            int index_cur_marker = num_grammar_markers_ + i;
            item.valid_ = false;
            item.extracted_marker_index_ = marker_index[i];
            geno_->get_geno_double(genobuf, i, &item);
            b_valids_[index_cur_marker] = item.valid_;
            if (item.valid_) {
                Eigen::Map<Eigen::VectorXd> cur_geno(item.geno_.data(), num_indi_);
                if (b_precise_covar_) condition_covar_bin_reg(cur_geno);
                Eigen::VectorXd pg = solver_v_.solve(cur_geno) - inverse_variance_covariates_ * (fixed_effect_estimator_ * cur_geno);
                Eigen::VectorXd wg = d_wp_.cwiseProduct(cur_geno);
                double gamma_value = cur_geno.dot(pg) / cur_geno.dot(wg);
                grammar_gamma_estimates_[index_cur_marker] = gamma_value;
            }
        }
        num_grammar_markers_ += n_marker;
        return;
    }

    const int batch_size = std::max(1, std::min(64, (int)(8 * 1024 * 1024 / (num_indi_ * sizeof(double)))));
    Eigen::MatrixXd genotype_matrix(num_indi_, std::min(batch_size, n_marker));
    std::vector<uint8_t> is_valids(n_marker);

    for (int start = 0; start < n_marker; start += batch_size) {
        int cur_size = std::min(batch_size, n_marker - start);
        auto xcur = genotype_matrix.leftCols(cur_size);

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            item.valid_ = false;
            item.extracted_marker_index_ = marker_index[i];
            geno_->get_geno_double(genobuf, i, &item);
            is_valids[i] = item.valid_;
            if (item.valid_) {
                memcpy(xcur.col(j).data(), item.geno_.data(), num_indi_ * sizeof(double));
            } else {
                xcur.col(j).setZero();
            }
        }

        if (b_precise_covar_) {
            Eigen::MatrixXd projected = covar_ * (covariate_pseudo_inverse_ * xcur);
            xcur -= projected;
        }

        Eigen::MatrixXd correction = inverse_variance_covariates_ * (fixed_effect_estimator_ * xcur);

        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            int index_cur_marker = num_grammar_markers_ + i;
            b_valids_[index_cur_marker] = is_valids[i];
            if (!is_valids[i]) {
                continue;
            }
            Eigen::VectorXd pg = solver_v_.solve(xcur.col(j)) - correction.col(j);
            const double* x_col = xcur.col(j).data();
            double numerator = 0, denominator = 0;
            for (uint32_t row = 0; row < num_indi_; row++) {
                const double x_value = x_col[row];
                numerator += x_value * pg[row];
                denominator += x_value * x_value * d_wp_[row];
            }
            grammar_gamma_estimates_[index_cur_marker] = numerator / denominator;
        }
    }
    num_grammar_markers_ += n_marker;
}

void FastFAM::est_bin_gamma() {
    int num_marker_rand = 2000;
    LOGGER.i(0, "\nTuning parameters using null SNPs...");
    auto total_markers_index = marker_->get_extract_index_autosome();
    const int num_extracted_markers = static_cast<int>(total_markers_index.size());
    if (num_extracted_markers < num_marker_rand) {
        LOGGER.e(0, "can't read " + std::to_string(num_marker_rand) + " SNPs from the autosomes for tuning.");
    }
    std::random_device rd;
    std::mt19937 gen(seed_);
    std::shuffle(total_markers_index.begin(), total_markers_index.end(), gen);

    // get previous threshold
    double pre_af = geno_->get_maf();
    double pre_info = geno_->get_filter_info();
    double pre_miss = geno_->get_filter_miss();
    if (options_.find("c-inf-no-filter") != options_.end()) {
        double mac20 = 10.0 / num_indi_;
        if (pre_af < mac20) {
            // mac 20
            geno_->set_maf(mac20);
        }
        if (pre_info < 0.3 && has_info_) {
            geno_->set_filter_info(0.3);
        }
        if (pre_miss < 0.9) {
            geno_->set_filter_miss(0.9);
        }
    }

    num_grammar_markers_ = 0;

    int n_model_snp = 200;
    int n_marker = 100;
    int cur_num_model = 0;

    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> call_backs;
    call_backs.emplace_back(std::bind(&FastFAM::bin_grammar_func, this, std::placeholders::_1, std::placeholders::_2));
    double cv_threshold = options_d_["cv_threshold"];

    LOGGER.ts("tuning");
    while (true) {
        cur_num_model += n_model_snp;
        if (cur_num_model > num_marker_rand) {
            LOGGER.e(0, "failed to estimate gamma. There are too many signals. You may use --cv-threshold to lower down the threshold.");
        }

        LOGGER << "  reading " << n_model_snp << " SNP..." << std::endl;
        grammar_gamma_estimates_.resize(cur_num_model);
        b_valids_.resize(cur_num_model);

        std::vector<uint32_t> marker_index(total_markers_index.begin() + cur_num_model - n_model_snp, total_markers_index.begin() + cur_num_model);
        std::sort(marker_index.begin(), marker_index.end());
        geno_->loop_double(marker_index, n_marker, true, true, false, false, call_backs);

        if (cur_num_model != num_grammar_markers_) {
            LOGGER.e(0, "some SNPs were not read successfully!");
        }

        double grammar_gamma_sum = 0;
        double grammar_gamma_squared_sum = 0;
        int n_valid_null = 0;

        for (int i = 0; i < cur_num_model; i++) {
            if (b_valids_[i]) {
                double cur_inf = grammar_gamma_estimates_[i];
                grammar_gamma_sum += cur_inf;
                grammar_gamma_squared_sum += cur_inf * cur_inf;
                n_valid_null++;
            }
        }
        if (n_valid_null < 100) {
            LOGGER << "Not enough null SNPs." << std::endl;
            continue;
        }

        grammar_gamma_ = grammar_gamma_sum / n_valid_null;

        double sumsq = grammar_gamma_squared_sum - grammar_gamma_ * grammar_gamma_ * n_valid_null;
        if (sumsq < 0 && sumsq > -1e-8) {
            sumsq = 0;
        }

        double grammar_gamma_standard_deviation = std::sqrt(sumsq / (n_valid_null - 1));
        double coefficient_of_variation = grammar_gamma_standard_deviation / grammar_gamma_;
        if (coefficient_of_variation < cv_threshold) {
            break;
        } else {
            LOGGER << "  GRAMMAR-Gamma value = " << grammar_gamma_ << ", CV = " << coefficient_of_variation << ", rerun " << std::endl;
        }
    }

    // reset back
    geno_->set_maf(pre_af);
    geno_->set_filter_info(pre_info);
    geno_->set_filter_miss(pre_miss);

    LOGGER.i(0, "Mean GRAMMAR-Gamma value = " + std::to_string(grammar_gamma_));
    LOGGER << "Tuning time: " << LOGGER.tp("tuning") << " seconds." << std::endl;
    std::ofstream o_inf;
    bool out_inf = false;
    if (options_.find("c-inf") != options_.end()) {
        o_inf.open(options_["out"] + ".cinf");
        if (!o_inf.is_open()) {
            LOGGER.e(0, "can't open [" + options_["out"] + ".cinf] to write.");
        }
        o_inf << "CHR\tSNP\tPOS\tA1\tA2\tcinf" << std::endl;
        out_inf = true;
    }
    if (out_inf) {
        o_inf.close();
    }
    grammar_gamma_estimates_.resize(0);
    b_valids_.resize(0);
}

void FastFAM::calculate_spa(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    if (b_save_bin_) {
        // Keep the byte-for-byte save-bin output on the original per-marker path.
        calculate_spa_marker(genobuf, marker_index);
        return;
    }

    int marker_count = marker_index.size();
    std::vector<uint8_t> is_valids(marker_count);
    const int batch_size = std::max(1, std::min(64, (int)(8 * 1024 * 1024 / (num_indi_ * sizeof(double)))));
    const int block_cap = std::min(batch_size, marker_count);
    Eigen::MatrixXd genotype_matrix(num_indi_, block_cap);
    Eigen::MatrixXd x_raw;
    if (b_precise_covar_) {
        x_raw.resize(num_indi_, block_cap);
    }
    std::vector<double> means(block_cap);
    static thread_local GenoBufItem item;
    static thread_local Eigen::VectorXd conditioned;
    static thread_local std::vector<uint32_t> index0;

    for (int start = 0; start < marker_count; start += batch_size) {
        int cur_size = std::min(batch_size, marker_count - start);
        auto xcur = genotype_matrix.leftCols(cur_size);

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            item.valid_ = false;
            item.extracted_marker_index_ = marker_index[i];
            geno_->get_geno_double(genobuf, i, &item);

            af_[i] = (float)item.af_;
            count_markers_[i] = item.n_valid_n_;
            info_[i] = item.info_;
            is_valids[i] = item.valid_;
            means[j] = item.mean_;
            if (item.valid_) {
                memcpy(xcur.col(j).data(), item.geno_.data(), num_indi_ * sizeof(double));
            } else {
                xcur.col(j).setZero();
            }
        }

        if (b_precise_covar_) {
            x_raw.leftCols(cur_size) = xcur;
            Eigen::MatrixXd projected = covar_ * (covariate_pseudo_inverse_ * xcur);
            xcur -= projected;
        }

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            if (!is_valids[i]) {
                continue;
            }

            // One pass over the marker computes the score and the variance
            // denominator used by the null and the saddlepoint paths.
            const double* x_col = xcur.col(j).data();
            double score_value = 0, weighted = 0;
            for (uint32_t row = 0; row < num_indi_; row++) {
                const double x_value = x_col[row];
                score_value += x_value * pheno_vec_mu_[row];
                weighted += x_value * x_value * d_wp_[row];
            }
            double var_snp = sqrt(weighted * grammar_gamma_);
            double chisq = std::abs(score_value) / var_snp;
            if (chisq < spa_cut_off_) {
                double p_value = stat_lib::pchisqd1(chisq * chisq);
                test_statistic_[i] = (float)score_value;
                test_standard_error_[i] = (float)var_snp;
                pval_[i] = p_value;
                padj_[i] = p_value;
                r_converge_[i] = 1;
                double beta_estimate = score_value / (var_snp * var_snp);
                beta_[i] = (float)beta_estimate;
                // qchisqd1(pchisqd1(chisq^2)) is chisq^2, so the standard
                // error is the same without the inverse-CDF round trip.
                // Keep the original expression at the distribution tails,
                // where the round trip saturates (P = 0 or 1).
                if (p_value > 0 && p_value < 1 && chisq > 0) {
                    se_[i] = std::abs(beta_estimate) / chisq;
                } else {
                    se_[i] = std::abs(beta_estimate) / sqrt(stat_lib::qchisqd1(p_value));
                }
                continue;
            }

            // The score and variance are computed before the extra covariate
            // conditioning that the saddlepoint approximation needs.
            const double* raw_ptr = b_precise_covar_ ? x_raw.col(j).data() : x_col;
            Eigen::Map<const Eigen::VectorXd> xvec2(raw_ptr, num_indi_);
            Eigen::Map<const Eigen::VectorXd> xscore(x_col, num_indi_);
            if (!b_precise_covar_) {
                conditioned.resize(num_indi_);
                conditioned = xvec2;
                condition_covar_bin_reg(conditioned);
                x_col = conditioned.data();
            }
            Eigen::Map<const Eigen::VectorXd> xvec(x_col, num_indi_);

            var_snp = std::sqrt(xscore.dot(d_wp_.cwiseProduct(xscore)) * grammar_gamma_);
            SPARes res;
            res.score_ = xscore.dot(pheno_vec_mu_);
            chisq = std::abs(res.score_) / var_snp;
            res.pval_ = stat_lib::pchisqd1(chisq * chisq);
            res.b_converge_ = true;

            index0.clear();
            double thresh = -means[j] + 1e-6;
            for (uint32_t row = 0; row < num_indi_; row++) {
                if (xvec2[row] > thresh) {
                    index0.push_back(row);
                }
            }

            double dot_product = xvec.dot(pheno_vec_);
            double qinv = dot_product - res.score_ - res.score_;
            SPA spa(mu_, dot_product, qinv, xvec, index0);
            spa.saddle_prob(&res);

            test_statistic_[i] = (float)res.score_;
            test_standard_error_[i] = (float)var_snp;
            pval_[i] = res.pval_;
            padj_[i] = res.adjusted_pvalue_;
            r_converge_[i] = res.b_converge_;
            double beta_estimate = res.score_ / (var_snp * var_snp);
            beta_[i] = (float)beta_estimate;
            se_[i] = std::abs(beta_estimate) / sqrt(stat_lib::qchisqd1(res.adjusted_pvalue_));
        }
    }

    output_res_spa(is_valids, marker_index);
}

void FastFAM::calculate_spa_marker(uintptr_t* genobuf, const std::vector<uint32_t>& marker_index) {
    int marker_count = marker_index.size();
    std::vector<uint8_t> is_valids(marker_count);
    static thread_local GenoBufItem item;
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        uint32_t cur_marker = marker_index[i];
        item.valid_ = false;
        item.extracted_marker_index_ = cur_marker;
        geno_->get_geno_double(genobuf, i, &item);

        af_[i] = (float)item.af_;
        count_markers_[i] = item.n_valid_n_;
        info_[i] = item.info_;
        is_valids[i] = item.valid_;
        if (!item.valid_) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> xvec(item.geno_.data(), num_indi_);
        Eigen::VectorXd xvec2 = xvec;

        if (b_precise_covar_) condition_covar_bin_reg(xvec);

        double var_snp = std::sqrt(xvec.dot(d_wp_.cwiseProduct(xvec)) * grammar_gamma_);

        SPARes res;
        res.score_ = xvec.dot(pheno_vec_mu_);
        double chisq = std::abs(res.score_) / var_snp;

        res.pval_ = stat_lib::pchisqd1(chisq * chisq);

        res.b_converge_ = true;
        if (chisq < spa_cut_off_) {
            res.adjusted_pvalue_ = res.pval_;
        } else {
            std::vector<uint32_t> index0;
            index0.reserve(num_indi_);
            double thresh = -item.mean_ + 1e-6;
            for (uint32_t sample_index = 0; sample_index < num_indi_; sample_index++) {
                if (xvec2[sample_index] > thresh) {
                    index0.push_back(sample_index);
                }
            }

            if (!b_precise_covar_) condition_covar_bin_reg(xvec);

            double dot_product = xvec.dot(pheno_vec_);
            double qinv = dot_product - res.score_ - res.score_;
            SPA spa(mu_, dot_product, qinv, xvec, index0);
            spa.saddle_prob(&res);
        }

        test_statistic_[i] = (float)res.score_; //* geno->RDev[cur_raw_marker];
        test_standard_error_[i] = (float)var_snp;
        pval_[i] = res.pval_;
        padj_[i] = res.adjusted_pvalue_;
        r_converge_[i] = res.b_converge_;
        double beta_estimate = res.score_ / (var_snp * var_snp);
        beta_[i] = (float)beta_estimate;
        se_[i] = std::abs(beta_estimate) / sqrt(stat_lib::qchisqd1(res.adjusted_pvalue_));
    }

    output_res_spa(is_valids, marker_index);
}
