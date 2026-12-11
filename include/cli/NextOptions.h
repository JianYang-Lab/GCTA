#pragma once

#include <string>
#include <vector>

namespace CLI {
class App;
}

namespace cli {

// Legacy allele-frequency threshold between the GWAS summary data and the LD
// reference sample: SNPs whose frequency differs by this much or more are
// dropped. It is the default of --diff-freq and the fixed threshold of
// gwas-adj-pc.
constexpr double FREQ_THRESH = 0.2;

// Runtime slice shared by the typed command families: the required
// output prefix, the OpenMP thread override (0 = follow OMP_NUM_THREADS,
// otherwise 1) and the --verbose peak-memory report of the shared runner.
struct RuntimeOptions {
    std::string out_;
    int threads_ = 0; // 0 = default: OMP_NUM_THREADS, otherwise 1
    bool verbose_ = false;
};

// Genotype input slice shared by the typed command families; the typed
// runners feed these fields into the shared
// PLINK loader.
struct GenotypeInputOptions {
    std::string bfile_;
    std::string mbfile_;
    // Raw-compatible BGEN and PGEN sources. Only the actions that register
    // them (data make-bed|freq|freq-x|recode-transposed, grm build) accept
    // them; sample_file_ pairs with BGEN input the way --sample did.
    std::string bgen_file_;
    std::string mbgen_file_;
    std::string sample_file_;
    std::string pfile_;
    std::string bpfile_;
    std::string mpfile_;
    std::string mbpfile_;
    std::string bim_file_;
    std::string fam_file_;
    std::string keep_file_;
    std::string remove_file_;
    std::string extract_file_;
    std::string exclude_file_;
    int chr_ = 0;     // 0 = unset
    int chr_end_ = 0; // 0 = same as chr_; set by the optional two-value data filter
    std::vector<int> chr_range_;
    bool autosome_ = false;
    double maf_ = 0.0;
    double max_maf_ = 0.0;
    std::string update_ref_allele_file_;
    std::string update_freq_file_;
    std::string update_sex_file_;
    int autosome_num_ = 22;

    // True when a BGEN (--bgen/--mbgen) or PGEN (--pfile/--bpfile/--mpfile/
    // --mbpfile) source is present.
    bool has_bgen_input() const {
        return !bgen_file_.empty() || !mbgen_file_.empty();
    }
    bool has_pgen_input() const {
        return !pfile_.empty() || !bpfile_.empty() || !mpfile_.empty() || !mbpfile_.empty();
    }
};

enum class DosageFormat {
    Mach,
    MachGz,
    Beagle,
};

struct DosageInputOptions {
    DosageFormat format_ = DosageFormat::Mach;
    std::string dose_file_;
    std::string info_file_;
    std::string update_imput_rsq_file_;
    double imput_rsq_ = 0.0;
};

struct DosageOptionValues {
    std::vector<std::string> mach_;
    std::vector<std::string> mach_gz_;
    std::vector<std::string> beagle_;
};

// Single-SNP and region filter slice of the shared PLINK loader (the legacy
// --extract-snp/--exclude-snp spellings and the four position windows). The
// shared loader applies these through apply_next_regions.
struct RegionFilterOptions {
    std::string extract_snp_;
    std::string exclude_snp_;
    std::string extract_region_snp_;
    std::string exclude_region_snp_;
    int extract_region_snp_kb_ = 0;
    int exclude_region_snp_kb_ = 0;
    int extract_region_chr_ = 0;
    int extract_region_bp_ = 0;
    int extract_region_kb_ = 0;
    int exclude_region_chr_ = 0;
    int exclude_region_bp_ = 0;
    int exclude_region_kb_ = 0;
};

// CLI11 multi-value holders of the region registration; the windows are
// parsed as separate tokens and resolved into RegionFilterOptions afterwards.
struct RegionFilterValues {
    std::vector<std::string> extract_region_snp_;
    std::vector<std::string> exclude_region_snp_;
    std::vector<int> extract_region_bp_;
    std::vector<int> exclude_region_bp_;
};

// CLI11 registration helpers for the slices above; they bind the same flags,
// validators and defaults as the COJO parser. The header only forward
// declares CLI::App so callers never include CLI11. --out and --threads are
// separate helpers so a command can keep the legacy option order in its help
// output (out before the input slice, threads after it). --verbose rides with
// the threads helper, so the independent ACAT early-exit — which registers
// neither — never accepts it and never prints the memory report.
void add_out_option(CLI::App& app, RuntimeOptions& options);
void add_threads_option(CLI::App& app, RuntimeOptions& options);
void add_genotype_input_options(CLI::App& app, GenotypeInputOptions& options,
                                bool allow_chr_range = false, bool allow_bgen_pgen = false);
void add_genotype_filter_options(CLI::App& app, GenotypeInputOptions& options,
                                 bool allow_chr_range = false);
// The six legacy region filters, registered in the legacy order and with their
// legacy help texts. Every PLINK-backed command that accepts them shares this
// registration; the dosage and v2 restrictions are resolved by the family
// parser after the parse.
void add_region_filter_options(CLI::App& app, RegionFilterOptions& region,
                               RegionFilterValues& values);
// Validates the raw region tokens and fills the typed values. Returns the
// usage message or "" when the filters are valid: single-SNP and region-snp
// spellings are mutually exclusive per side, region windows are integers in
// [1, 100000] kb, the bp chromosome is in [1, 100], and every given window
// must share one kb value (the loader keeps one shared window).
std::string resolve_region_filters(const CLI::App& used, const RegionFilterValues& values,
                                   RegionFilterOptions& region);
// Whether any of the six region filters was given on the parsed action.
bool has_region_filter(const CLI::App& used);
void add_dosage_input_options(CLI::App& app, GenotypeInputOptions& input,
                              DosageInputOptions& dosage, DosageOptionValues& values,
                              bool allow_chr_range = false, bool allow_bgen = false,
                              bool allow_pgen = false);
void resolve_dosage_input(const DosageOptionValues& values, DosageInputOptions& dosage);
void add_autosome_num_option(CLI::App& app, GenotypeInputOptions& options);

// --update-sex is a separate helper because only some families expose it (the
// GRM build needs per-sample sex for the X chromosome and dominance slices);
// families that skip it keep update_sex_file_ empty, which the runner ignores.
void add_update_sex_option(CLI::App& app, GenotypeInputOptions& options);

} // namespace cli
