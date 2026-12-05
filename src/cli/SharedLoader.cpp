#include "cli/SharedLoaderOptions.h"

#include "cli/NextOptions.h"

#include "data/individual/GenotypeData.h"

#include "infra/Logger.h"

#include <ostream>

namespace cli {

void apply_next_input(const GenotypeInputOptions& input, const RuntimeOptions& runtime,
                      SharedLoaderOptions& data) {
    data.out_ = runtime.out_;
    if (!input.bfile_.empty()) {
        data.bfile_flag_ = 1;
        data.bfile_ = input.bfile_;
    } else if (!input.mbfile_.empty()) {
        data.bfile_flag_ = 2;
        data.bfile_list_ = input.mbfile_;
    }
    data.keep_indi_file_ = input.keep_file_;
    data.remove_indi_file_ = input.remove_file_;
    data.extract_snp_file_ = input.extract_file_;
    data.exclude_snp_file_ = input.exclude_file_;
    data.extract_chr_start_ = input.chr_;
    data.extract_chr_end_ = input.chr_end_ > 0 ? input.chr_end_ : input.chr_;
    data.autosome_flag_ = input.autosome_;
    data.maf_ = input.maf_;
    data.max_maf_ = input.max_maf_;
    data.update_ref_a_file_ = input.update_ref_allele_file_;
    data.update_freq_file_ = input.update_freq_file_;
    data.update_sex_file_ = input.update_sex_file_;
    data.autosome_num_ = input.autosome_num_;
}

void apply_next_dosage_input(const DosageInputOptions& dosage, SharedLoaderOptions& data) {
    if (dosage.dose_file_.empty()) return;
    data.dose_file_ = dosage.dose_file_;
    data.dose_info_file_ = dosage.info_file_;
    data.dose_mach_flag_ = dosage.format_ == DosageFormat::Mach;
    data.dose_mach_gz_flag_ = dosage.format_ == DosageFormat::MachGz;
    data.dose_beagle_flag_ = dosage.format_ == DosageFormat::Beagle;
    data.dose_rsq_cutoff_ = dosage.imput_rsq_;
    data.update_imp_rsq_file_ = dosage.update_imput_rsq_file_;
}

void apply_next_autosome(SharedLoaderOptions& data) {
    if (!data.autosome_flag_) return;
    if (data.extract_chr_start_ == data.extract_chr_end_ && data.extract_chr_start_ != 0) {
        LOGGER << "Warning: --autosome option omitted. You have specified the chromosome to analysis." << std::endl;
    } else {
        data.extract_chr_start_ = 1;
        data.extract_chr_end_ = data.autosome_num_;
    }
}

void read_bfile_genotypes(SharedLoaderOptions& data, GenotypeData& genotype_data) {
    // Read the list, if there are multiple bfiles
    if (data.bfile_flag_ == 2) data.multi_bfiles_ = genotype_data.read_bfile_list(data.bfile_list_);
    // Start to read the genotypes
    if (data.bfile_flag_ == 1) genotype_data.read_famfile(data.bfile_ + ".fam");
    else genotype_data.read_multi_famfiles(data.multi_bfiles_);
    if (!data.keep_indi_file_.empty()) genotype_data.keep_indi(data.keep_indi_file_);
    if (!data.remove_indi_file_.empty()) genotype_data.remove_indi(data.remove_indi_file_);
    if (!data.update_sex_file_.empty()) genotype_data.update_sex(data.update_sex_file_);
    if (!data.blup_indi_file_.empty()) genotype_data.read_indi_blup(data.blup_indi_file_);
    if (data.bfile_flag_ == 1) genotype_data.read_bimfile(data.bfile_ + ".bim");
    else genotype_data.read_multi_bimfiles(data.multi_bfiles_);
    if (!data.extract_snp_file_.empty()) genotype_data.extract_snp(data.extract_snp_file_);
    if (data.extract_chr_start_ > 0) genotype_data.extract_chr(data.extract_chr_start_, data.extract_chr_end_);
    if (data.extract_region_chr_ > 0) genotype_data.extract_region_bp(data.extract_region_chr_, data.extract_region_bp_, data.extract_region_wind_);
    if (!data.extract_snp_name_.empty()) {
        if (data.extract_region_wind_ > 0) genotype_data.extract_region_snp(data.extract_snp_name_, data.extract_region_wind_);
        else genotype_data.extract_single_snp(data.extract_snp_name_);
    }
    if (!data.exclude_snp_file_.empty()) genotype_data.exclude_snp(data.exclude_snp_file_);
    if (data.exclude_region_chr_ > 0) genotype_data.exclude_region_bp(data.exclude_region_chr_, data.exclude_region_bp_, data.extract_region_wind_);
    if (!data.exclude_snp_name_.empty()) {
        if (data.extract_region_wind_ > 0) genotype_data.exclude_region_snp(data.exclude_snp_name_, data.extract_region_wind_);
        else genotype_data.exclude_single_snp(data.exclude_snp_name_);
    }
    if (!data.update_ref_a_file_.empty()) genotype_data.update_ref_a(data.update_ref_a_file_);
    if (data.ld_) genotype_data.read_ld_target_snps(data.ld_file_);
    if (data.bfile_flag_ == 1) genotype_data.read_bedfile(data.bfile_ + ".bed");
    else genotype_data.read_multi_bedfiles(data.multi_bfiles_);

    if (!data.update_imp_rsq_file_.empty()) genotype_data.update_imp_rsq(data.update_imp_rsq_file_);
    if (!data.update_freq_file_.empty()) genotype_data.update_freq(data.update_freq_file_);
    if (data.dose_rsq_cutoff_ > 0.0) genotype_data.filter_imp_rsq(data.dose_rsq_cutoff_);
    if (data.maf_ > 0) genotype_data.filter_snp_maf(data.maf_);
    if (data.max_maf_ > 0.0) genotype_data.filter_snp_max_maf(data.max_maf_);
}

void read_dosage_genotypes(SharedLoaderOptions& data, GenotypeData& genotype_data) {
    if (data.dose_mach_flag_) genotype_data.read_imp_info_mach(data.dose_info_file_);
    else if (data.dose_mach_gz_flag_) genotype_data.read_imp_info_mach_gz(data.dose_info_file_);
    else if (data.dose_beagle_flag_) genotype_data.read_imp_info_beagle(data.dose_info_file_);
    if (!data.extract_snp_file_.empty()) genotype_data.extract_snp(data.extract_snp_file_);
    if (!data.exclude_snp_file_.empty()) genotype_data.exclude_snp(data.exclude_snp_file_);
    if (!data.extract_snp_name_.empty()) genotype_data.extract_single_snp(data.extract_snp_name_);
    if (!data.exclude_snp_name_.empty()) genotype_data.exclude_single_snp(data.exclude_snp_name_);
    if (data.extract_chr_start_ > 0) LOGGER << "Warning: the option --chr, --autosome or --nonautosome is inactive for dosage data." << std::endl;
    if (!data.update_ref_a_file_.empty()) genotype_data.update_ref_a(data.update_ref_a_file_);
    if (data.dose_mach_flag_) genotype_data.read_imp_dose_mach(data.dose_file_, data.keep_indi_file_, data.remove_indi_file_, data.blup_indi_file_);
    else if (data.dose_mach_gz_flag_) genotype_data.read_imp_dose_mach_gz(data.dose_file_, data.keep_indi_file_, data.remove_indi_file_, data.blup_indi_file_);
    else if (data.dose_beagle_flag_) genotype_data.read_imp_dose_beagle(data.dose_file_, data.keep_indi_file_, data.remove_indi_file_, data.blup_indi_file_);
    if (!data.update_sex_file_.empty()) genotype_data.update_sex(data.update_sex_file_);
    if (!data.update_imp_rsq_file_.empty()) genotype_data.update_imp_rsq(data.update_imp_rsq_file_);
    if (!data.update_freq_file_.empty()) genotype_data.update_freq(data.update_freq_file_);
    if (data.dose_rsq_cutoff_ > 0.0) genotype_data.filter_imp_rsq(data.dose_rsq_cutoff_);
    if (data.maf_ > 0.0) genotype_data.filter_snp_maf(data.maf_);
    if (data.max_maf_ > 0.0) genotype_data.filter_snp_max_maf(data.max_maf_);
}

void read_next_genotypes(const DosageInputOptions& dosage, SharedLoaderOptions& data,
                         GenotypeData& genotype_data) {
    apply_next_dosage_input(dosage, data);
    if (!data.dose_file_.empty()) {
        read_dosage_genotypes(data, genotype_data);
        return;
    }
    apply_next_autosome(data);
    read_bfile_genotypes(data, genotype_data);
}

} // namespace cli
