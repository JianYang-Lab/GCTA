#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"
#include "infra/random_normal.h"
#include "infra/file_utils.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

LegacySimulationOptions::LegacySimulationOptions()
    : simu_seed_(-random_normal::rand_seed()) {
}

void apply_legacy_simulation_option(LegacySimulationOptions& options,
                                    const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id_)) {
    case LegacyOptionId::SimuQt:
        options.simu_qt_flag_ = true;
        LOGGER << "--simu-qt" << std::endl;
        break;
    case LegacyOptionId::SimuCc:
        options.simu_cc_ = true;
        options.simu_case_num_ = static_cast<int>(option.integer(0));
        options.simu_control_num_ = static_cast<int>(option.integer(1));
        LOGGER << "--simu-cc " << options.simu_case_num_ << " "
               << options.simu_control_num_ << std::endl;
        if (options.simu_case_num_ < 10) {
            LOGGER.e(0,
                     "--simu-cc, Invalid number of cases. Minimum number 10.");
        }
        if (options.simu_control_num_ < 10) {
            LOGGER.e(0,
                     "--simu-cc, Invalid number of controls. Minimum number 10.");
        }
        break;
    case LegacyOptionId::SimuRep:
        options.simu_rep_ = static_cast<int>(option.integer());
        LOGGER << "--simu-rep " << options.simu_rep_ << std::endl;
        if (options.simu_rep_ < 1 || options.simu_rep_ > 10000) {
            LOGGER.e(0,
                     "--simu-rep should be within the range from 1 to 10000.");
        }
        break;
    case LegacyOptionId::SimuHsq:
        options.simu_h2_ = option.real();
        LOGGER << "--simu-hsq " << options.simu_h2_ << std::endl;
        if (options.simu_h2_ > 1.0 || options.simu_h2_ < 0.0) {
            LOGGER.e(0,
                     "--simu-h2 should be within the range from 0 to 1.");
        }
        break;
    case LegacyOptionId::SimuK:
        options.simu_k_ = option.real();
        LOGGER << "--simu-k " << options.simu_k_ << std::endl;
        if (options.simu_k_ > 0.5 || options.simu_k_ < 0.0001) {
            LOGGER.e(0,
                     "--simu-K should be within the range from 0.0001 to 0.5.");
        }
        break;
    case LegacyOptionId::SimuCausalLoci:
        options.simu_causal_ = option.text();
        LOGGER << "--simu-causal-loci " << options.simu_causal_ << std::endl;
        require_file_exists(options.simu_causal_);
        break;
    case LegacyOptionId::SimuEmbayesb:
        options.simu_emb_flag_ = true;
        LOGGER << "--simu-embayesb" << std::endl;
        break;
    case LegacyOptionId::SimuOuputCausal:
        options.simu_output_causal_ = true;
        LOGGER << "--simu-output-causal" << std::endl;
        break;
    case LegacyOptionId::SimuSeed:
        options.simu_seed_ = option.real();
        LOGGER << "--simu-seed " << options.simu_seed_ << std::endl;
        if (options.simu_seed_ <= 100) {
            LOGGER.e(0, "--simu-seed should be >100.");
        }
        break;
    case LegacyOptionId::SimuEffMod:
        options.simu_eff_mod_ = static_cast<int>(option.integer());
        LOGGER << "--simu-eff-mod " << options.simu_eff_mod_ << std::endl;
        if (options.simu_eff_mod_ != 0 && options.simu_eff_mod_ != 1) {
            LOGGER.e(0, "--simu-eff-mod should be 0 or 1.");
        }
        break;
    case LegacyOptionId::HapmapGenetDst:
        options.hapmap_genet_dst_ = true;
        options.hapmap_genet_dst_file_ = option.text();
        LOGGER << "--hapmap-genet-dst " << options.hapmap_genet_dst_file_ << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id_));
    }
}

} // namespace cli
