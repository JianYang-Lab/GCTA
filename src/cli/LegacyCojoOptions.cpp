#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"
#include "infra/file_utils.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void apply_legacy_cojo_option(LegacyCojoOptions& options,
                              const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id_)) {
    case LegacyOptionId::CojoFile:
        options.massoc_file_ = option.text();
        LOGGER << "--cojo-file " << options.massoc_file_ << std::endl;
        require_file_exists(options.massoc_file_);
        break;
    case LegacyOptionId::CojoSlct:
    case LegacyOptionId::CojoStepwise:
        options.massoc_slct_flag_ = true;
        options.massoc_mld_slct_alg_ = 0;
        LOGGER << option.flag_ << std::endl;
        break;
    case LegacyOptionId::CojoForward:
        options.massoc_slct_flag_ = true;
        options.massoc_mld_slct_alg_ = 1;
        LOGGER << "--cojo-forward" << std::endl;
        break;
    case LegacyOptionId::CojoBackward:
        options.massoc_slct_flag_ = true;
        options.massoc_mld_slct_alg_ = 2;
        LOGGER << "--cojo-backward" << std::endl;
        break;
    case LegacyOptionId::CojoTopSnps:
        options.massoc_slct_flag_ = true;
        options.massoc_top_snps_ = static_cast<int>(option.integer());
        LOGGER << "--cojo-top-SNPs " << options.massoc_top_snps_ << std::endl;
        if (options.massoc_top_snps_ < 1 || options.massoc_top_snps_ > 10000) {
            LOGGER.e(0,
                     "\n --cojo-top-SNPs should be within the range from 1 to 10000.\n");
        }
        break;
    case LegacyOptionId::CojoActualGeno:
        options.massoc_actual_geno_flag_ = false;
        LOGGER << "--cojo-actual-geno is deprecated currently." << std::endl;
        break;
    case LegacyOptionId::CojoP:
        options.massoc_p_ = option.real();
        LOGGER << "--cojo-p " << options.massoc_p_ << std::endl;
        if (options.massoc_p_ > 0.05 || options.massoc_p_ <= 0) {
            LOGGER.e(0,
                     "\n --cojo-p should be within the range from 0 to 0.05.\n");
        }
        break;
    case LegacyOptionId::RestrictOutputPC:
        options.massoc_out_p_thresh_ = option.real();
        break;
    case LegacyOptionId::CojoCollinear:
        options.massoc_collinear_ = option.real();
        LOGGER << "--cojo-collinear " << options.massoc_collinear_ << std::endl;
        if (options.massoc_collinear_ > 0.99 || options.massoc_collinear_ < 0.01) {
            LOGGER.e(0,
                     "\n --cojo-collinear should be within the ragne from 0.01 to 0.99.\n");
        }
        break;
    case LegacyOptionId::CojoWind:
        options.massoc_wind_ = static_cast<int>(option.integer());
        LOGGER << "--cojo-wind " << options.massoc_wind_ << std::endl;
        if (options.massoc_wind_ > 100000) {
            LOGGER.e(0,
                     "\n invalid value for --cojo-wind. Valid range: 100 ~ 100000\n");
        }
        options.massoc_wind_ *= 1000;
        break;
    case LegacyOptionId::CojoJoint:
        options.massoc_joint_flag_ = true;
        LOGGER << "--cojo-joint" << std::endl;
        break;
    case LegacyOptionId::CojoCond:
        options.massoc_cond_snplist_ = option.text();
        LOGGER << "--cojo-cond " << options.massoc_cond_snplist_ << std::endl;
        break;
    case LegacyOptionId::CojoGc:
        options.massoc_gc_flag_ = true;
        if (option.values_.empty()) {
            options.massoc_gc_val_ = -1;
            LOGGER << "--cojo-gc " << std::endl;
        } else {
            options.massoc_gc_val_ = option.real();
            if (options.massoc_gc_val_ < 1 || options.massoc_gc_val_ > 10) {
                LOGGER.e(0,
                         "\n invalid value specified after --cojo-gc.\n");
            }
            LOGGER << "--cojo-gc " << option.text() << std::endl;
        }
        break;
    case LegacyOptionId::CojoSblup:
        options.massoc_sblup_flag_ = true;
        options.massoc_sblup_fac_ = option.real();
        LOGGER << "--cojo-sblup " << options.massoc_sblup_fac_ << std::endl;
        if (options.massoc_sblup_fac_ < 0) {
            LOGGER.e(0, "\n invalid value for --cojo-sblup.\n");
        }
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id_));
    }
}

} // namespace cli
