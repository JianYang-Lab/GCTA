#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"
#include "infra/file_utils.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void apply_legacy_ld_option(LegacyLdOptions& options,
                            LegacyGeneralOptions& general,
                            const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id_)) {
    case LegacyOptionId::Ld:
        options.ld_ = true;
        options.ld_file_ = option.text();
        LOGGER << "--ld " << options.ld_file_ << std::endl;
        require_file_exists(options.ld_file_);
        break;
    case LegacyOptionId::LdStep:
        options.ld_search_ = true;
        options.ld_step_ = static_cast<int>(option.integer());
        LOGGER << "--ld-step " << options.ld_step_ << std::endl;
        if (options.ld_step_ < 1 || options.ld_step_ > 20) {
            LOGGER.e(0, "\n --ld-step should be within the range from 1 to 20.\n");
        }
        break;
    case LegacyOptionId::LdWind:
    case LegacyOptionId::LdPruningWind:
    case LegacyOptionId::MakeGrmWtWind:
        options.ld_wind_ = option.real();
        LOGGER << option.flag_ << " " << options.ld_wind_ << std::endl;
        options.ld_wind_ *= 1000;
        if (options.ld_wind_ < 1e3 || options.ld_wind_ > 2e7) {
            LOGGER.e(0, "\n  " + option.flag_ + " should be 1Kb or 20Mb.\n");
        }
        break;
    case LegacyOptionId::LdSig:
        options.ld_sig_ = option.real();
        LOGGER << "--ld-sig " << options.ld_sig_ << std::endl;
        if (options.ld_sig_ <= 0) {
            LOGGER.e(0, "\n --ld-sig should be > 0.\n");
        }
        break;
    case LegacyOptionId::LdI:
        options.ld_i_ = true;
        LOGGER << "--ld-i" << std::endl;
        break;
    case LegacyOptionId::LdPruning:
        general.thread_flag_ = true;
        options.ld_prune_rsq_ = option.real();
        LOGGER << "--ld-pruning " << options.ld_prune_rsq_ << std::endl;
        if (options.ld_prune_rsq_ < 0.0001 || options.ld_prune_rsq_ > 0.9999) {
            LOGGER.e(0,
                     "\n --ld-pruning should be within the range from 0.0001 to 0.9999.\n");
        }
        break;
    case LegacyOptionId::LdScore:
        options.ld_score_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << "--ld-score" << std::endl;
        break;
    case LegacyOptionId::LdScoreAdj:
        options.ldscore_adj_flag_ = true;
        LOGGER << "--ld-score-adj" << std::endl;
        break;
    case LegacyOptionId::LdScoreMulti:
        options.ld_score_flag_ = true;
        general.thread_flag_ = true;
        options.ld_score_multi_file_ = option.text();
        LOGGER << "--ld-score-multi " << options.ld_score_multi_file_ << std::endl;
        require_file_exists(options.ld_score_multi_file_);
        break;
    case LegacyOptionId::LdRsqCutoff:
        options.ld_rsq_cutoff_ = option.real();
        LOGGER << "--ld-rsq-cutoff " << options.ld_rsq_cutoff_ << std::endl;
        if (options.ld_rsq_cutoff_ < 0.0 || options.ld_rsq_cutoff_ > 1.0) {
            LOGGER.e(0, "\n  " + option.flag_ + " should be within the range from 0 to 1.\n");
        }
        break;
    case LegacyOptionId::LdMaxRsq:
        options.ld_max_rsq_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << "--ld-max-rsq" << std::endl;
        break;
    case LegacyOptionId::LdScoreRegion:
        options.ld_mean_rsq_seg_flag_ = true;
        general.thread_flag_ = true;
        if (option.values_.empty()) {
            options.ld_seg_ = 200;
        } else {
            options.ld_seg_ = static_cast<int>(option.integer());
        }
        LOGGER << "--ld-score-region" << std::endl;
        if (options.ld_seg_ < 10) {
            LOGGER.e(0,
                     "\n the input value for --ld-score-region needs to be > 10.\n");
        }
        options.ld_seg_ *= 1000;
        break;
    case LegacyOptionId::LdFile:
        options.ld_file_ = option.text();
        LOGGER << "--ld-file " << options.ld_file_ << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id_));
    }
}

} // namespace cli
