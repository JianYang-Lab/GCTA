#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"
#include "infra/file_utils.h"

#include <cmath>
#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void apply_legacy_bat_option(LegacyBatOptions& options,
                             LegacyGeneralOptions& general,
                             const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id_)) {
    case LegacyOptionId::FastBatLdCutoff:
        options.sbat_ld_cutoff_ = std::sqrt(option.real());
        LOGGER << "--fastBAT-ld-cutoff "
               << options.sbat_ld_cutoff_ * options.sbat_ld_cutoff_ << std::endl;
        if (options.sbat_ld_cutoff_ <= 0.1) {
            LOGGER.e(0, "\n --fastBAT_ld_cutoff should be > 0.1\n");
        }
        break;
    case LegacyOptionId::FastBatWriteSnpset:
        options.sbat_write_snpset_ = true;
        LOGGER << "--fastBAT-write-snpset" << std::endl;
        break;
    case LegacyOptionId::FastBat:
        options.sbat_s_assoc_file_ = option.text();
        LOGGER << "--fastBAT " << options.sbat_s_assoc_file_ << std::endl;
        require_file_exists(options.sbat_s_assoc_file_);
        break;
    case LegacyOptionId::FastBatGeneList:
        options.sbat_g_anno_file_ = option.text();
        LOGGER << "--fastBAT-gene-list " << options.sbat_g_anno_file_ << std::endl;
        require_file_exists(options.sbat_g_anno_file_);
        break;
    case LegacyOptionId::FastBatSetList:
        options.sbat_snpset_file_ = option.text();
        LOGGER << "--fastBAT-set-list " << options.sbat_snpset_file_ << std::endl;
        require_file_exists(options.sbat_snpset_file_);
        break;
    case LegacyOptionId::FastBatWind:
        options.sbat_wind_ = static_cast<int>(option.integer());
        LOGGER << "--fastBAT-wind " << options.sbat_wind_ << std::endl;
        if (options.sbat_wind_ < 0 || options.sbat_wind_ > 1000) {
            LOGGER.e(0,
                     "\n invalid value for --fastBAT-wind. Valid range: 0 ~ 1000\n");
        }
        options.sbat_wind_ *= 1000;
        break;
    case LegacyOptionId::FastBatSeg:
        options.sbat_seg_flag_ = true;
        general.thread_flag_ = true;
        if (option.values_.empty()) {
            options.sbat_seg_size_ = 100;
        } else {
            options.sbat_seg_size_ = static_cast<int>(option.integer());
        }
        LOGGER << "--fastBAT-seg " << options.sbat_seg_size_ << std::endl;
        if (options.sbat_seg_size_ < 10 || options.sbat_seg_size_ > 10000) {
            LOGGER.e(0,
                     "\n invalid value for --fastBAT-seg. Valid range: 10 ~ 10000\n");
        }
        options.sbat_seg_size_ *= 1000;
        break;
    case LegacyOptionId::MBatSvdGamma:
        options.mbat_svd_gamma_ = option.real();
        LOGGER << "--mBAT-svd-gamma " << options.mbat_svd_gamma_ << std::endl;
        if (options.mbat_svd_gamma_ <= 0.8) {
            LOGGER.e(0, "\n --mBAT-svd-gamma recommend to be 0.9\n");
        }
        break;
    case LegacyOptionId::MBatWriteSnpset:
        options.mbat_write_snpset_ = true;
        LOGGER << "--mBAT-write-snpset" << std::endl;
        break;
    case LegacyOptionId::MBatPrintAllP:
        options.mbat_print_all_p_ = true;
        LOGGER << "--mBAT-print-all-p" << std::endl;
        break;
    case LegacyOptionId::MBatCombo:
        options.mbat_s_assoc_file_ = option.text();
        LOGGER << "--mBAT-combo " << options.mbat_s_assoc_file_ << std::endl;
        require_file_exists(options.mbat_s_assoc_file_);
        break;
    case LegacyOptionId::MBatGeneList:
        options.mbat_g_anno_file_ = option.text();
        LOGGER << "--mBAT-gene-list " << options.mbat_g_anno_file_ << std::endl;
        require_file_exists(options.mbat_g_anno_file_);
        break;
    case LegacyOptionId::MBatSetList:
        options.mbat_snpset_file_ = option.text();
        LOGGER << "--mBAT-set-list " << options.mbat_snpset_file_ << std::endl;
        require_file_exists(options.mbat_snpset_file_);
        break;
    case LegacyOptionId::MBatWind:
        options.mbat_wind_ = static_cast<int>(option.integer());
        LOGGER << "--mBAT-wind " << options.mbat_wind_ << std::endl;
        if (options.mbat_wind_ < 0 || options.mbat_wind_ > 1000) {
            LOGGER.e(0,
                     "\n invalid value for --mBAT-wind. Valid range: 0 ~ 1000\n");
        }
        options.mbat_wind_ *= 1000;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id_));
    }
}

} // namespace cli
