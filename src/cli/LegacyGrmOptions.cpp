#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void apply_legacy_grm_option(LegacyGrmOptions& options,
                             LegacyGeneralOptions& general,
                             const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id_)) {
    case LegacyOptionId::Mgrm:
    case LegacyOptionId::MgrmBin:
        options.m_grm_flag_ = true;
        options.grm_file_ = option.text();
        LOGGER << option.flag_ << " " << options.grm_file_ << std::endl;
        break;
    case LegacyOptionId::MgrmGz:
        options.m_grm_flag_ = true;
        options.m_grm_bin_flag_ = false;
        options.grm_bin_flag_ = false;
        options.grm_file_ = option.text();
        LOGGER << "--mgrm-gz " << options.grm_file_ << std::endl;
        break;
    case LegacyOptionId::Grm:
    case LegacyOptionId::GrmBin:
        options.grm_flag_ = true;
        options.grm_file_ = option.text();
        LOGGER << option.flag_ << " " << options.grm_file_ << std::endl;
        break;
    case LegacyOptionId::GrmGz:
        options.grm_flag_ = true;
        options.m_grm_bin_flag_ = false;
        options.grm_bin_flag_ = false;
        options.grm_file_ = option.text();
        LOGGER << "--grm-gz " << options.grm_file_ << std::endl;
        break;
    case LegacyOptionId::RmHighLd:
        options.rm_high_ld_cutoff_ = option.real();
        LOGGER << "--rm-high-ld " << options.rm_high_ld_cutoff_ << std::endl;
        if (options.rm_high_ld_cutoff_ <= 0 || options.rm_high_ld_cutoff_ >= 1) {
            LOGGER.e(0,
                     "\n the value to be specified after --rm-high-ld should be within the range from 0 to 1.\n");
        }
        break;
    case LegacyOptionId::MakeGrm:
    case LegacyOptionId::MakeGrmV1:
    case LegacyOptionId::MakeGrmBin:
        options.make_grm_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << option.flag_ << std::endl;
        break;
    case LegacyOptionId::MakeGrmGz:
        options.make_grm_flag_ = true;
        options.grm_out_bin_flag_ = false;
        general.thread_flag_ = true;
        LOGGER << "--make-grm-gz" << std::endl;
        break;
    case LegacyOptionId::MakeGrmAlg:
        options.make_grm_flag_ = true;
        options.make_grm_mtd_ = static_cast<int>(option.integer());
        general.thread_flag_ = true;
        LOGGER << "--make-grm-alg " << options.make_grm_mtd_ << std::endl;
        if (options.make_grm_mtd_ < 0 || options.make_grm_mtd_ > 1) {
            LOGGER.e(0, "\n --make-grm-alg should be 0 or 1.\n");
        }
        break;
    case LegacyOptionId::MakeGrmF3:
        options.make_grm_flag_ = true;
        options.make_grm_f3_flag_ = true;
        options.grm_out_bin_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << "--make-grm-f3" << std::endl;
        break;
    case LegacyOptionId::MakeGrmDV1:
    case LegacyOptionId::MakeGrmDBin:
        options.make_grm_flag_ = true;
        options.dominance_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << option.flag_ << std::endl;
        break;
    case LegacyOptionId::MakeGrmDGz:
        options.make_grm_flag_ = true;
        options.dominance_flag_ = true;
        options.grm_out_bin_flag_ = false;
        general.thread_flag_ = true;
        LOGGER << "--make-grm-d-gz" << std::endl;
        break;
    case LegacyOptionId::Dominance:
        options.dominance_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << "--dominance" << std::endl;
        break;
    case LegacyOptionId::MakeGrmXchr:
    case LegacyOptionId::MakeGrmXchrBin:
        options.make_grm_flag_ = true;
        options.make_grm_xchar_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << option.flag_ << std::endl;
        break;
    case LegacyOptionId::MakeGrmXchrGz:
        options.make_grm_flag_ = true;
        options.make_grm_xchar_flag_ = true;
        options.grm_out_bin_flag_ = false;
        general.thread_flag_ = true;
        LOGGER << "--make-grm-xchr-gz" << std::endl;
        break;
    case LegacyOptionId::MakeGrmInbred:
    case LegacyOptionId::MakeGrmInbredBin:
        options.make_grm_flag_ = true;
        options.make_grm_inbred_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << option.flag_ << std::endl;
        break;
    case LegacyOptionId::MakeGrmInbredGz:
        options.make_grm_flag_ = true;
        options.grm_out_bin_flag_ = false;
        options.make_grm_inbred_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << "--make-grm-inbred-gz" << std::endl;
        break;
    case LegacyOptionId::GrmAdj:
        options.grm_adj_fac_ = option.real();
        LOGGER << "--grm-adj " << options.grm_adj_fac_ << std::endl;
        if (options.grm_adj_fac_ < 0 || options.grm_adj_fac_ > 1) {
            LOGGER.e(0,
                     "\n the value to be specified after --grm-adj should be within the range from 0 to 1.\n");
        }
        break;
    case LegacyOptionId::Dc:
        options.dosage_compen_ = static_cast<int>(option.integer());
        LOGGER << "--dc " << options.dosage_compen_ << std::endl;
        if (options.dosage_compen_ != 0 && options.dosage_compen_ != 1) {
            LOGGER.e(0,
                     "\n the value to be specified after --dc should be 0 or 1.\n");
        }
        break;
    case LegacyOptionId::GrmCutoff:
    case LegacyOptionId::GrmCutoffV1:
        options.grm_cutoff_ = option.real();
        if (options.grm_cutoff_ >= -1 && options.grm_cutoff_ <= 2) {
            LOGGER << "--grm-cutoff" << options.grm_cutoff_ << std::endl;
        } else {
            options.grm_cutoff_ = -2;
        }
        break;
    case LegacyOptionId::MakeBK:
        options.b_k_threshold_ = option.real();
        if (options.b_k_threshold_ < 0 || options.b_k_threshold_ > 1) {
            LOGGER.e(0, "\n --make-bK threshold should be range from 0 to 1.\n");
        } else {
            LOGGER << "--make-bK " << options.b_k_threshold_ << std::endl;
        }
        break;
    case LegacyOptionId::Pca:
        options.pca_flag_ = true;
        general.thread_flag_ = true;
        if (option.values_.empty()) {
            options.out_pc_num_ = 20;
        } else {
            options.out_pc_num_ = static_cast<int>(option.integer());
        }
        LOGGER << "--pca " << options.out_pc_num_ << std::endl;
        if (options.out_pc_num_ < 1) {
            LOGGER.e(0,
                     "\n the value to be specified after --pca should be positive.\n");
        }
        break;
    case LegacyOptionId::GrmAlign:
        options.align_grm_flag_ = true;
        general.thread_flag_ = true;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id_));
    }
}

} // namespace cli
