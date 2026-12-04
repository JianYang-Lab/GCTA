#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"
#include "infra/file_utils.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void apply_legacy_data_option(LegacyDataOptions& options,
                              LegacyGeneralOptions& general,
                              const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id_)) {
    case LegacyOptionId::Bfile:
        options.bfile_flag_ = 1;
        options.bfile_ = option.text();
        LOGGER << "--bfile " << options.bfile_ << std::endl;
        break;
    case LegacyOptionId::Mbfile:
        options.bfile_flag_ = 2;
        options.bfile_list_ = option.text();
        LOGGER << "--mbfile " << options.bfile_list_ << std::endl;
        break;
    case LegacyOptionId::MakeBed:
        options.make_bed_flag_ = true;
        LOGGER << "--make-bed " << std::endl;
        break;
    case LegacyOptionId::Bfile2:
        options.bfile2_flag_ = true;
        options.bfile2_ = option.text();
        LOGGER << "--bfile2 " << options.bfile2_ << std::endl;
        break;
    case LegacyOptionId::DosageMach:
        options.dose_mach_flag_ = true;
        options.dose_beagle_flag_ = false;
        options.dose_file_ = option.text(0);
        options.dose_info_file_ = option.text(1);
        LOGGER << "--dosage-mach " << options.dose_file_ << " "
               << options.dose_info_file_ << std::endl;
        break;
    case LegacyOptionId::DosageMachGz:
        options.dose_mach_gz_flag_ = true;
        options.dose_beagle_flag_ = false;
        options.dose_file_ = option.text(0);
        options.dose_info_file_ = option.text(1);
        LOGGER << "--dosage-mach-gz " << options.dose_file_ << " "
               << options.dose_info_file_ << std::endl;
        break;
    case LegacyOptionId::DosageBeagle:
        options.dose_beagle_flag_ = true;
        options.dose_mach_flag_ = false;
        options.dose_mach_gz_flag_ = false;
        options.dose_file_ = option.text(0);
        options.dose_info_file_ = option.text(1);
        LOGGER << "--dosage-beagle " << options.dose_file_ << " "
               << options.dose_info_file_ << std::endl;
        break;
    case LegacyOptionId::ImputRsq:
        options.dose_rsq_cutoff_ = option.real();
        LOGGER << "--imput-rsq " << options.dose_rsq_cutoff_ << std::endl;
        if (options.dose_rsq_cutoff_ < 0.0 || options.dose_rsq_cutoff_ > 1.0) {
            LOGGER.e(0, "\n  --imput-rsq should be within the range from 0 to 1.\n");
        }
        break;
    case LegacyOptionId::UpdateImputRsq:
        options.update_imp_rsq_file_ = option.text();
        LOGGER << "--update-imput-rsq " << options.update_imp_rsq_file_ << std::endl;
        require_file_exists(options.update_imp_rsq_file_);
        break;
    case LegacyOptionId::UpdateFreq:
        options.update_freq_file_ = option.text();
        LOGGER << "--update-freq " << options.update_freq_file_ << std::endl;
        require_file_exists(options.update_freq_file_);
        break;
    case LegacyOptionId::UpdateRefAllele:
        options.update_ref_a_file_ = option.text();
        LOGGER << "--update-ref-allele " << options.update_ref_a_file_ << std::endl;
        require_file_exists(options.update_ref_a_file_);
        break;
    case LegacyOptionId::Keep:
        options.keep_indi_file_ = option.text();
        LOGGER << "--keep " << options.keep_indi_file_ << std::endl;
        require_file_exists(options.keep_indi_file_);
        break;
    case LegacyOptionId::Remove:
        options.remove_indi_file_ = option.text();
        LOGGER << "--remove " << options.remove_indi_file_ << std::endl;
        require_file_exists(options.remove_indi_file_);
        break;
    case LegacyOptionId::UpdateSex:
        options.update_sex_file_ = option.text();
        LOGGER << "--update-sex " << options.update_sex_file_ << std::endl;
        require_file_exists(options.update_sex_file_);
        break;
    case LegacyOptionId::Chr:
        options.extract_chr_start_ = options.extract_chr_end_ =
            static_cast<int>(option.integer());
        LOGGER << "--chr " << options.extract_chr_start_ << std::endl;
        if (options.extract_chr_start_ < 1 || options.extract_chr_start_ > 100) {
            LOGGER.e(0, "\n --chr should be within the range from 1 to 100.\n");
        }
        break;
    case LegacyOptionId::AutosomeNum:
        options.autosome_num_ = static_cast<int>(option.integer());
        LOGGER << "--autosome-num " << options.autosome_num_ << std::endl;
        if (options.autosome_num_ < 1 || options.autosome_num_ > 100) {
            LOGGER.e(0,
                     "\n  invalid number specified after the option --autosome-num.\n");
        }
        break;
    case LegacyOptionId::Autosome:
        options.autosome_flag_ = true;
        LOGGER << "--autosome" << std::endl;
        break;
    case LegacyOptionId::Extract:
        options.extract_snp_file_ = option.text();
        LOGGER << "--extract " << options.extract_snp_file_ << std::endl;
        require_file_exists(options.extract_snp_file_);
        break;
    case LegacyOptionId::Exclude:
        options.exclude_snp_file_ = option.text();
        LOGGER << "--exclude " << options.exclude_snp_file_ << std::endl;
        require_file_exists(options.exclude_snp_file_);
        break;
    case LegacyOptionId::ExtractSnp:
        options.extract_snp_name_ = option.text();
        LOGGER << "--extract-snp " << options.extract_snp_name_ << std::endl;
        break;
    case LegacyOptionId::ExcludeSnp:
        options.exclude_snp_name_ = option.text();
        LOGGER << "--exclude-snp " << options.exclude_snp_name_ << std::endl;
        break;
    case LegacyOptionId::ExtractRegionSnp:
        options.extract_snp_name_ = option.text(0);
        options.extract_region_wind_ = static_cast<int>(option.integer(1));
        LOGGER << "--extract-region-snp " << options.extract_snp_name_ << " "
               << options.extract_region_wind_ << "Kb" << std::endl;
        options.extract_region_wind_ *= 1000;
        if (options.extract_region_wind_ < 1000 || options.extract_region_wind_ > 1e8) {
            LOGGER.e(0,
                     "\n the second parameter of --extract-region is distance in Kb unit. It should take value between 1 and 1e5.");
        }
        break;
    case LegacyOptionId::ExcludeRegionSnp:
        options.exclude_snp_name_ = option.text(0);
        options.extract_region_wind_ = static_cast<int>(option.integer(1));
        LOGGER << "--exclude-region-snp " << options.exclude_snp_name_
               << options.extract_region_wind_ << "Kb" << std::endl;
        options.extract_region_wind_ *= 1000;
        if (options.extract_region_wind_ < 1000 || options.extract_region_wind_ > 1e8) {
            LOGGER.e(0,
                     "\n the second parameter of --exclude-region is distance in Kb unit. It should take value between 1 and 1e5.");
        }
        break;
    case LegacyOptionId::ExtractRegionBp:
        options.extract_region_chr_ = static_cast<int>(option.integer(0));
        options.extract_region_bp_ = static_cast<int>(option.integer(1));
        options.extract_region_wind_ = static_cast<int>(option.integer(2));
        LOGGER << "--extract-region-bp " << options.extract_region_chr_ << " "
               << options.extract_region_bp_ << " " << options.extract_region_wind_
               << "Kb" << std::endl;
        options.extract_region_wind_ *= 1000;
        if (options.extract_region_wind_ < 1000 || options.extract_region_wind_ > 1e8) {
            LOGGER.e(0,
                     "\n the second parameter of --extract-region is distance in Kb unit. It should take value between 1 and 1e5.");
        }
        break;
    case LegacyOptionId::ExcludeRegionBp:
        options.exclude_region_chr_ = static_cast<int>(option.integer(0));
        options.exclude_region_bp_ = static_cast<int>(option.integer(1));
        options.extract_region_wind_ = static_cast<int>(option.integer(2));
        LOGGER << "--exclude-region-bp " << options.exclude_region_chr_ << " "
               << options.exclude_region_bp_ << " " << options.extract_region_wind_
               << "Kb" << std::endl;
        options.extract_region_wind_ *= 1000;
        if (options.extract_region_wind_ < 1000 || options.extract_region_wind_ > 1e8) {
            LOGGER.e(0,
                     "\n the second parameter of --exclude-region is distance in Kb unit. It should take value between 1 and 1e5.");
        }
        break;
    case LegacyOptionId::Maf:
        options.maf_ = option.real();
        LOGGER << "--maf " << options.maf_ << std::endl;
        if (options.maf_ < 0 || options.maf_ > 0.5) {
            LOGGER.e(0, "\n  --maf should be within the range from 0 to 0.5.\n");
        }
        break;
    case LegacyOptionId::MaxMaf:
        options.max_maf_ = option.real();
        LOGGER << "--max-maf " << options.max_maf_ << std::endl;
        if (options.max_maf_ <= 0) {
            LOGGER.e(0, "\n  --max-maf should be > 0.\n");
        }
        break;
    case LegacyOptionId::Out:
        options.out_ = option.text();
        LOGGER << "--out " << options.out_ << std::endl;
        break;
    case LegacyOptionId::FreqV1:
        options.out_freq_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << "--freq-v1" << std::endl;
        break;
    case LegacyOptionId::Freq:
        options.out_freq_flag_ = true;
        general.thread_flag_ = true;
        LOGGER << "--freq" << std::endl;
        break;
    case LegacyOptionId::Ssq:
        options.out_ssq_flag_ = true;
        LOGGER << "--ssq" << std::endl;
        break;
    case LegacyOptionId::Recode:
        options.recode_ = true;
        general.thread_flag_ = true;
        LOGGER << "--recode" << std::endl;
        break;
    case LegacyOptionId::RecodeNomiss:
        options.recode_nomiss_ = true;
        general.thread_flag_ = true;
        LOGGER << "--recode-nomiss" << std::endl;
        break;
    case LegacyOptionId::RecodeStd:
        options.recode_std_ = true;
        general.thread_flag_ = true;
        LOGGER << "--recode-std" << std::endl;
        break;
    case LegacyOptionId::SaveRam:
        options.save_ram_ = true;
        LOGGER << "--save-ram" << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id_));
    }
}

} // namespace cli
