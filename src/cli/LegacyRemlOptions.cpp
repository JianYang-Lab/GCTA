#include "analysis/stat/StatLib.h"

#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"
#include "cli/OptionSpec.h"

#include "infra/Logger.h"
#include "infra/file_utils.h"

#include <cstddef>
#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void apply_legacy_reml_option(LegacyRemlOptions& options,
                              LegacyGrmOptions& grm,
                              LegacyGeneralOptions& general,
                              const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id_)) {
    case LegacyOptionId::HeReg:
        options.he_reg_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << "--HEreg" << std::endl;
        break;
    case LegacyOptionId::HeRegBivar:
        options.he_reg_bivar_flag_ = true;
        general.thread_flag_ = true;
        if (option.values_.size() == 1) {
            LOGGER.e(0,
                     "\n --HEreg-bivar. Please specify two traits for the bivariate HE regression analysis.");
        }
        if (option.values_.empty()) {
            options.mphen_ = 1;
            options.mphen2_ = 2;
        } else {
            options.mphen_ = static_cast<int>(option.integer(0));
            options.mphen2_ = static_cast<int>(option.integer(1));
        }
        if (options.mphen_ < 1 || options.mphen2_ < 1 || options.mphen_ == options.mphen2_) {
            LOGGER.e(0, "\n --HEreg-bivar. Invalid input parameters.");
        }
        LOGGER << "--HEreg-bivar " << options.mphen_ << " " << options.mphen2_
               << std::endl;
        break;
    case LegacyOptionId::Reml:
        options.reml_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << "--reml" << std::endl;
        if (grm.m_grm_flag_) options.no_lrt_ = true;
        break;
    case LegacyOptionId::Prevalence:
        options.prevalence_flag_ = true;
        options.prevalence_ = option.real();
        LOGGER << "--prevalence " << options.prevalence_ << std::endl;
        if (options.prevalence_ <= 0 || options.prevalence_ >= 1) {
            LOGGER.e(0, "\n --prevalence should be between 0 to 1.\n");
        }
        break;
    case LegacyOptionId::RemlPredRand:
        options.pred_rand_eff_ = true;
        LOGGER << "--reml-pred-rand" << std::endl;
        break;
    case LegacyOptionId::CvBlup:
        options.cv_blup_ = true;
        LOGGER << "--cvblup" << std::endl;
        break;
    case LegacyOptionId::RemlEstFix:
        options.est_fix_eff_ = true;
        LOGGER << "--reml-est-fix" << std::endl;
        break;
    case LegacyOptionId::RemlEstFixVarcov:
        options.est_fix_eff_ = true;
        options.est_fix_eff_var_ = true;
        LOGGER << "--reml-est-fix-varcov" << std::endl;
        break;
    case LegacyOptionId::RemlAlg:
        options.reml_mtd_ = static_cast<int>(option.integer());
        LOGGER << "--reml-alg " << options.reml_mtd_ << std::endl;
        if (options.reml_mtd_ < 0 || options.reml_mtd_ > 2) {
            LOGGER.e(0, "\n  --reml-alg should be 0, 1 or 2.\n");
        }
        break;
    case LegacyOptionId::RemlNoConstrain:
        options.reml_flag_ = true;
        options.no_constrain_ = true;
        LOGGER << "--reml-no-constrain" << std::endl;
        break;
    case LegacyOptionId::RemlPriors:
        for (std::size_t index = 0; index < option.values_.size(); index++) {
            options.reml_priors_.push_back(option.real(index));
        }
        LOGGER << "--reml-priors ";
        {
            bool err_flag = false;
            for (const double value : options.reml_priors_) {
                LOGGER << value << " ";
                if (value > 1.0 || value < -10.0) err_flag = true;
            }
            LOGGER << std::endl;
            if (err_flag || options.reml_priors_.empty()) {
                LOGGER.e(0,
                         "\n  --reml-priors. Prior values of variance explained should be between 0 and 1.\n");
            }
        }
        break;
    case LegacyOptionId::RemlPriorsVar:
    case LegacyOptionId::RemlFixedVar:
        if (option.id_ == static_cast<OptionId>(LegacyOptionId::RemlFixedVar)) {
            options.reml_fixed_var_flag_ = true;
        }
        for (std::size_t index = 0; index < option.values_.size(); index++) {
            options.reml_priors_var_.push_back(option.real(index));
        }
        LOGGER << option.flag_ << " ";
        {
            bool err_flag = false;
            for (const double value : options.reml_priors_var_) {
                LOGGER << value << " ";
                if (value < 0.0) err_flag = true;
            }
            (void)err_flag;
            LOGGER << std::endl;
            if (options.reml_priors_var_.empty()) {
                LOGGER.e(0, "\n  " + option.flag_ + ". Prior values of variance components are required.\n");
            }
        }
        break;
    case LegacyOptionId::RemlNoLrt:
        options.no_lrt_ = true;
        LOGGER << "--reml-no-lrt" << std::endl;
        break;
    case LegacyOptionId::RemlLrt:
        options.no_lrt_ = false;
        options.reml_lrt_flag_ = true;
        options.reml_drop_.clear();
        for (std::size_t index = 0; index < option.values_.size(); index++) {
            options.reml_drop_.push_back(
                static_cast<int>(option.integer(index)));
        }
        LOGGER << "--reml-lrt ";
        {
            bool err_flag = false;
            for (const int value : options.reml_drop_) {
                LOGGER << value << " ";
                if (value < 1) err_flag = true;
            }
            LOGGER << std::endl;
            if (err_flag || options.reml_drop_.empty()) {
                LOGGER.e(0,
                         "\n invalid values specified after --reml-lrt.\n");
            }
        }
        break;
    case LegacyOptionId::RemlMaxit:
        options.max_iter_ = static_cast<int>(option.integer());
        LOGGER << "--reml-maxit " << options.max_iter_ << std::endl;
        if (options.max_iter_ < 1 || options.max_iter_ > 10000) {
            LOGGER.e(0,
                     "\n --reml-maxit should be within the range from 1 to 10000.\n");
        }
        break;
    case LegacyOptionId::RemlBendV:
        LOGGER << "--reml-bendV " << std::endl;
        break;
    case LegacyOptionId::RemlForceConverge:
        options.reml_force_converge_flag_ = true;
        LOGGER << "--reml-force-converge " << std::endl;
        break;
    case LegacyOptionId::RemlAllowNoConverge:
        options.reml_no_converge_flag_ = true;
        LOGGER << "--reml-allow-no-converge " << std::endl;
        break;
    case LegacyOptionId::RemlBending:
        options.reml_bending_ = true;
        LOGGER << "--reml-bending " << std::endl;
        break;
    case LegacyOptionId::RemlAmzvc:
        options.reml_allow_constrain_run_ = true;
        LOGGER << "--reml-amzvc" << std::endl;
        break;
    case LegacyOptionId::RemlDiagOne:
        options.reml_diag_one_ = true;
        LOGGER << "--reml-diag-one " << std::endl;
        break;
    case LegacyOptionId::RemlDiagVAdj:
        options.reml_diag_v_adj_ = static_cast<int>(option.integer());
        LOGGER << "--reml-diagV-adj " << options.reml_diag_v_adj_ << std::endl;
        break;
    case LegacyOptionId::RemlDiagMul:
        options.reml_diag_mul_ = option.real();
        LOGGER << "--reml-diag-mul " << options.reml_diag_mul_ << std::endl;
        break;
    case LegacyOptionId::RemlInvMtd:
        options.reml_inv_method_ = static_cast<int>(option.integer());
        LOGGER << "--reml-inv-mtd " << options.reml_inv_method_ << std::endl;
        break;
    case LegacyOptionId::Pheno:
        options.phen_file_ = option.text();
        LOGGER << "--pheno " << options.phen_file_ << std::endl;
        require_file_exists(options.phen_file_);
        break;
    case LegacyOptionId::Mpheno:
        options.mphen_ = static_cast<int>(option.integer());
        LOGGER << "--mpheno " << options.mphen_ << std::endl;
        if (options.mphen_ < 1) LOGGER.e(0, "--mpheno should be > 0.");
        break;
    case LegacyOptionId::Qcovar:
        options.qcovar_file_ = option.text();
        LOGGER << "--qcovar " << options.qcovar_file_ << std::endl;
        require_file_exists(options.qcovar_file_);
        break;
    case LegacyOptionId::Covar:
        options.covar_file_ = option.text();
        LOGGER << "--covar " << options.covar_file_ << std::endl;
        require_file_exists(options.covar_file_);
        break;
    case LegacyOptionId::RemlResDiag:
        options.weight_file_ = option.text();
        LOGGER << "--reml-res-diag " << options.weight_file_ << std::endl;
        require_file_exists(options.weight_file_);
        break;
    case LegacyOptionId::Gxqe:
        options.qgxe_file_ = option.text();
        LOGGER << "--gxqe " << options.qgxe_file_ << std::endl;
        require_file_exists(options.qgxe_file_);
        break;
    case LegacyOptionId::Gxe:
        options.gxe_file_ = option.text();
        LOGGER << "--gxe " << options.gxe_file_ << std::endl;
        require_file_exists(options.gxe_file_);
        break;
    case LegacyOptionId::BlupSnp:
        options.blup_snp_flag_ = true;
        options.blup_indi_file_ = option.text();
        LOGGER << "--blup-snp " << options.blup_indi_file_ << std::endl;
        require_file_exists(options.blup_indi_file_);
        break;
    case LegacyOptionId::RemlWfam:
        options.reml_flag_ = true;
        options.within_family_ = true;
        LOGGER << "--reml-wfam " << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id_));
    }
}

void apply_legacy_bivar_reml_option(LegacyRemlOptions& options,
                                    LegacyGeneralOptions& general,
                                    const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id_)) {
    case LegacyOptionId::RemlBivar:
        options.bivar_reml_flag_ = true;
        general.thread_flag_ = true;
        if (option.values_.size() == 1) {
            LOGGER.e(0,
                     "\n --reml-bivar. Please specify two traits for the bivariate REML analysis.");
        }
        if (option.values_.empty()) {
            options.mphen_ = 1;
            options.mphen2_ = 2;
        } else {
            options.mphen_ = static_cast<int>(option.integer(0));
            options.mphen2_ = static_cast<int>(option.integer(1));
        }
        if (options.mphen_ < 1 || options.mphen2_ < 1 || options.mphen_ == options.mphen2_) {
            LOGGER.e(0, "\n --reml-bivar. Invalid input parameters.");
        }
        LOGGER << "--reml-bivar " << options.mphen_ << " " << options.mphen2_
               << std::endl;
        break;
    case LegacyOptionId::RemlBivarPrevalence:
        if (option.values_.empty() || option.values_.size() > 2) {
            LOGGER.e(0,
                     "\n  --reml-bivar-prevalence. Please specify the prevalence of the two diseases.");
        }
        if (option.values_.size() == 2) {
            const double first = option.real(0);
            const double second = option.real(1);
            if (first < 0.0 || first > 1.0 || second < 0.0 || second > 1.0) {
                LOGGER.e(0,
                         "\n  --reml-bivar-prevalence. Disease prevalence should be between 0 and 1.");
            }
            LOGGER << "--reml-bivar-prevalence " << first << " " << second
                   << std::endl;
            options.prevalence_ = first;
            options.prevalence2_ = second;
        } else {
            const double value = option.real(0);
            if (value < 0.0 || value > 1.0) {
                LOGGER.e(0,
                         "\n --reml-bivar-prevalence. Disease prevalence should be between 0 and 1.");
            }
            LOGGER << "--reml-bivar-prevalence " << value << std::endl;
            options.prevalence_ = options.prevalence2_ = value;
        }
        break;
    case LegacyOptionId::RemlBivarNocove:
        options.ignore_ce_ = true;
        LOGGER << "--reml-bivar-nocove" << std::endl;
        break;
    case LegacyOptionId::RemlBivarLrtRg:
        for (std::size_t index = 0; index < option.values_.size(); index++) {
            options.fixed_rg_val_.push_back(option.real(index));
        }
        LOGGER << "--reml-bivar-lrt-rg ";
        {
            bool err_flag = false;
            for (const double value : options.fixed_rg_val_) {
                LOGGER << value << " ";
                if (value > 1.0 || value < -1.0) err_flag = true;
            }
            LOGGER << std::endl;
            if (err_flag || options.fixed_rg_val_.empty()) {
                LOGGER.e(0,
                         "\n --reml-bivar-lrt-rg. Any input parameter should be within the range from -1 to 1.\n");
            }
            bool have_zero = false;
            if (stat_lib::nearly_equal(options.fixed_rg_val_[0], 0.0)) {
                have_zero = true;
            }
            for (std::size_t index = 1; index < options.fixed_rg_val_.size();
                 index++) {
                if ((stat_lib::nearly_not_equal(options.fixed_rg_val_[0], 0.0) && have_zero) || (stat_lib::nearly_equal(options.fixed_rg_val_[0], 0.0) && !have_zero)) {
                    LOGGER.e(0,
                             "\n --reml-bivar-lrt-rg. Input parameters should be all zero or all non-zero values.\n");
                }
            }
        }
        break;
    case LegacyOptionId::RemlBivarNoConstrain:
        options.bivar_no_constrain_ = true;
        LOGGER << "--reml-bivar-no-constrain" << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id_));
    }
}

} // namespace cli
