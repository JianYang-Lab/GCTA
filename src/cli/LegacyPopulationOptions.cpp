#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"
#include "infra/file_utils.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void apply_legacy_population_option(LegacyPopulationOptions& options,
                                    LegacyGrmOptions& grm,
                                    LegacyGeneralOptions& general,
                                    const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id_)) {
    case LegacyOptionId::Paa:
        options.paa_file_ = option.text();
        LOGGER << "--paa " << options.paa_file_ << std::endl;
        require_file_exists(options.paa_file_);
        break;
    case LegacyOptionId::Ibc:
        grm.ibc_ = true;
        LOGGER << "--ibc" << std::endl;
        break;
    case LegacyOptionId::IbcAll:
        grm.ibc_ = grm.ibc_all_ = true;
        LOGGER << "--ibc-all" << std::endl;
        break;
    case LegacyOptionId::PcLoading:
        options.pcl_flag_ = true;
        general.thread_flag_ = true;
        options.pc_file_ = option.text();
        LOGGER << "--pc-loading " << options.pc_file_ << std::endl;
        break;
    case LegacyOptionId::ProjectLoading:
        options.project_flag_ = true;
        general.thread_flag_ = true;
        options.project_file_ = option.text(0);
        options.project_n_ = static_cast<int>(option.integer(1));
        LOGGER << "--project-loading " << options.project_file_ << " "
               << options.project_n_ << std::endl;
        if (options.project_n_ < 1 || options.project_n_ > 1e3) {
            LOGGER.e(0, "\n invalid number of PCs to output");
        }
        break;
    case LegacyOptionId::GwasAdjPc:
        options.gwas_data_flag_ = true;
        options.pcadjust_list_file_ = option.text();
        LOGGER << "--gwas-adj-pc " << options.pcadjust_list_file_ << std::endl;
        require_file_exists(options.pcadjust_list_file_);
        break;
    case LegacyOptionId::GwasAdjPcWind:
        options.pc_adj_wind_size_ = static_cast<int>(option.integer());
        LOGGER << "--gwas-adj-pc-wind " << options.pc_adj_wind_size_ << std::endl;
        break;
    case LegacyOptionId::Fst:
        options.fst_flag_ = true;
        LOGGER << "--fst " << std::endl;
        break;
    case LegacyOptionId::SubPopu:
        options.subpopu_file_ = option.text();
        LOGGER << "--sub-popu " << options.subpopu_file_ << std::endl;
        require_file_exists(options.subpopu_file_);
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id_));
    }
}

} // namespace cli
