#pragma once

#include <string>
#include <vector>

class GenotypeData;

namespace cli {

struct RuntimeOptions;
struct GenotypeInputOptions;
struct DosageInputOptions;

// CLI-neutral loader state for the PLINK/dosage readers of the legacy
// GenotypeData layer. Both the raw legacy invocation (through an explicit
// conversion) and the typed runners fill this one struct, so neither path
// depends on the other's option types.
struct SharedLoaderOptions {
    std::string bfile_;
    std::string bfile2_;
    std::string bfile_list_;
    std::string update_sex_file_;
    std::string update_freq_file_;
    std::string update_ref_a_file_;
    std::string keep_indi_file_;
    std::string remove_indi_file_;
    std::string extract_snp_file_;
    std::string exclude_snp_file_;
    std::string extract_snp_name_;
    std::string exclude_snp_name_;
    std::string out_ = "gcta";

    bool snp_major_ = false;
    bool make_bed_flag_ = false;
    bool dose_mach_flag_ = false;
    bool dose_mach_gz_flag_ = false;
    bool dose_beagle_flag_ = false;
    bool bfile2_flag_ = false;
    bool out_freq_flag_ = false;
    bool out_ssq_flag_ = false;
    bool ref_a_ = false;
    bool recode_ = false;
    bool recode_nomiss_ = false;
    bool recode_std_ = false;
    bool save_ram_ = false;
    bool autosome_flag_ = false;

    int bfile_flag_ = 0;
    int autosome_num_ = 22;
    int extract_chr_start_ = 0;
    int extract_chr_end_ = 0;
    int extract_region_chr_ = 0;
    int extract_region_bp_ = 0;
    int extract_region_wind_ = 0;
    int exclude_region_chr_ = 0;
    int exclude_region_bp_ = 0;
    int exclude_region_wind_ = 0;

    std::string dose_file_;
    std::string dose_info_file_;
    std::string update_imp_rsq_file_;

    double maf_ = 0.0;
    double max_maf_ = 0.0;
    double dose_rsq_cutoff_ = 0.0;

    std::vector<std::string> multi_bfiles_;

    // Loader inputs that used to live in other legacy slices: the LD target
    // SNP list, the high-LD cutoff handed to the GenotypeData constructor,
    // the individual BLUP list and the typed simulation seed. Defaults match
    // the legacy slices they replace; the typed simu runner still computes
    // its random default seed itself.
    bool ld_ = false;
    std::string ld_file_;
    double rm_high_ld_cutoff_ = -1.0;
    std::string blup_indi_file_;
    double simu_seed_ = 0.0;
};

// Maps the typed CLI slices onto the neutral loader state so the typed
// runners feed the same read_bfile_genotypes loader as the legacy path.
void apply_next_input(const GenotypeInputOptions& input, const RuntimeOptions& runtime,
                      SharedLoaderOptions& data);
void apply_next_dosage_input(const DosageInputOptions& dosage, SharedLoaderOptions& data);

// The legacy validation widens --autosome to the full autosome span, or keeps
// an explicit --chr and warns that --autosome was dropped. Shared verbatim by
// the typed runners; the X-chromosome override of a runner applies afterwards.
void apply_next_autosome(SharedLoaderOptions& data);

// Reads the fam/bim/bed filesets and applies the shared keep/remove/extract/
// update/maf chain. Shared verbatim by the legacy invocation and the typed
// runners so both see the same data state and log order.
void read_bfile_genotypes(SharedLoaderOptions& data, GenotypeData& genotype_data);
void read_dosage_genotypes(SharedLoaderOptions& data, GenotypeData& genotype_data);

// Dispatches to the dosage or the PLINK reader from one typed command: a
// dosage input takes precedence, otherwise the autosome interaction is
// applied and the bfile chain runs.
void read_next_genotypes(const DosageInputOptions& dosage, SharedLoaderOptions& data,
                         GenotypeData& genotype_data);

} // namespace cli
