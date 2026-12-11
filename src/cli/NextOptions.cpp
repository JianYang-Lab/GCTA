// Shared typed option slices for the typed command families and their
// CLI11 registration helpers. Pure registration: no logger, no thread state,
// no data files.

#include "cli/NextOptions.h"

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

#include <charconv>
#include <system_error>

namespace cli {
namespace {

bool parse_integer(const std::string& text, int& value) {
    const char* const begin = text.data();
    const char* const end = begin + text.size();
    const std::from_chars_result result = std::from_chars(begin, end, value);
    return result.ec == std::errc() && result.ptr == end;
}

std::string region_snp_error(const CLI::App& used, const std::string& flag,
                             const std::vector<std::string>& values,
                             std::string& snp, int& window_kb) {
    if (given_count(used, flag) == 0) return "";
    snp = values.at(0);
    if (!parse_integer(values.at(1), window_kb) || window_kb < 1 || window_kb > 100000) {
        return flag + " window must be an integer in [1, 100000] kb";
    }
    return "";
}

std::string region_bp_error(const CLI::App& used, const std::string& flag,
                            const std::vector<int>& values, int& chromosome,
                            int& position, int& window_kb) {
    if (given_count(used, flag) == 0) return "";
    chromosome = values.at(0);
    position = values.at(1);
    window_kb = values.at(2);
    if (chromosome < 1 || chromosome > 100) return flag + " chromosome must be in [1, 100]";
    if (window_kb < 1 || window_kb > 100000) {
        return flag + " window must be an integer in [1, 100000] kb";
    }
    return "";
}

} // namespace

void add_out_option(CLI::App& app, RuntimeOptions& options) {
    app.add_option("--out", options.out_, "Output prefix")->required();
}

void add_threads_option(CLI::App& app, RuntimeOptions& options) {
    app.add_option("--threads", options.threads_, "Number of threads")
        ->check(CLI::Range(1, 1000));
    app.add_flag("--verbose", options.verbose_, "Print the peak and virtual memory after a successful run");
}

void add_genotype_input_options(CLI::App& app, GenotypeInputOptions& options, bool allow_chr_range,
                                bool allow_bgen_pgen) {
    auto* input = app.add_option_group(
        "genotype input",
        allow_bgen_pgen ? "exactly one of --bfile, --mbfile, --bgen, --mbgen, --pfile, --bpfile, "
                          "--mpfile or --mbpfile"
                        : "exactly one of --bfile or --mbfile");
    input->add_option("--bfile", options.bfile_, "PLINK binary fileset prefix");
    input->add_option("--mbfile", options.mbfile_, "File of PLINK binary fileset prefixes");
    if (allow_bgen_pgen) {
        input->add_option("--bgen", options.bgen_file_, "BGEN version 1.2+ genotype file")
            ->check(CLI::ExistingFile);
        input->add_option("--mbgen", options.mbgen_file_, "File of BGEN filename prefixes")
            ->check(CLI::ExistingFile);
        input->add_option("--pfile", options.pfile_, "PLINK2 pgen/pvar/psam prefix");
        input->add_option("--bpfile", options.bpfile_, "Prefix of a fam/bim/pgen fileset");
        input->add_option("--mpfile", options.mpfile_, "File of pgen/pvar/psam prefixes");
        input->add_option("--mbpfile", options.mbpfile_, "File of fam/bim/pgen prefixes");
        app.add_option("--sample", options.sample_file_, "Sample information file for BGEN input")
            ->check(CLI::ExistingFile);
    }
    input->require_option(1);
    add_genotype_filter_options(app, options, allow_chr_range);
}

void add_genotype_filter_options(CLI::App& app, GenotypeInputOptions& options, bool allow_chr_range) {
    app.add_option("--keep", options.keep_file_, "File of individuals to keep")
        ->check(CLI::ExistingFile);
    app.add_option("--remove", options.remove_file_, "File of individuals to remove")
        ->check(CLI::ExistingFile);
    app.add_option("--extract", options.extract_file_, "File of SNPs to keep")
        ->check(CLI::ExistingFile);
    app.add_option("--exclude", options.exclude_file_, "File of SNPs to remove")
        ->check(CLI::ExistingFile);
    if (allow_chr_range) {
        app.add_option("--chr", options.chr_range_, "Restrict to one chromosome or an inclusive range")
            ->expected(1, 2)
            ->check(CLI::Range(1, 100));
    } else {
        app.add_option("--chr", options.chr_, "Restrict to one chromosome")
            ->check(CLI::Range(1, 100));
    }
    app.add_flag("--autosome", options.autosome_, "Restrict to autosomes");
    app.add_option("--maf", options.maf_, "Filter SNPs below this MAF threshold")
        ->check(CLI::Range(0.0, 0.5));
    app.add_option("--max-maf", options.max_maf_, "Filter SNPs above this MAF threshold");
    app.add_option("--update-ref-allele", options.update_ref_allele_file_,
                   "File of reference alleles to update")
        ->check(CLI::ExistingFile);
    app.add_option("--update-freq", options.update_freq_file_, "File of allele frequencies to update")
        ->check(CLI::ExistingFile);
}

void add_region_filter_options(CLI::App& app, RegionFilterOptions& region,
                               RegionFilterValues& values) {
    app.add_option("--extract-snp", region.extract_snp_, "Include only this SNP");
    app.add_option("--exclude-snp", region.exclude_snp_, "Exclude this SNP");
    app.add_option("--extract-region-snp", values.extract_region_snp_,
                   "Include SNPs within a window of this SNP: name and kb")
        ->expected(2);
    app.add_option("--exclude-region-snp", values.exclude_region_snp_,
                   "Exclude SNPs within a window of this SNP: name and kb")
        ->expected(2);
    app.add_option("--extract-region-bp", values.extract_region_bp_,
                   "Include a position window: chromosome, position and kb")
        ->expected(3);
    app.add_option("--exclude-region-bp", values.exclude_region_bp_,
                   "Exclude a position window: chromosome, position and kb")
        ->expected(3);
}

std::string resolve_region_filters(const CLI::App& used, const RegionFilterValues& values,
                                   RegionFilterOptions& region) {
    if (given_count(used, "--extract-snp") > 0 && given_count(used, "--extract-region-snp") > 0) {
        return "--extract-snp and --extract-region-snp are mutually exclusive";
    }
    if (given_count(used, "--exclude-snp") > 0 && given_count(used, "--exclude-region-snp") > 0) {
        return "--exclude-snp and --exclude-region-snp are mutually exclusive";
    }

    std::string error = region_snp_error(used, "--extract-region-snp", values.extract_region_snp_,
                                         region.extract_region_snp_, region.extract_region_snp_kb_);
    if (error.empty()) {
        error = region_snp_error(used, "--exclude-region-snp", values.exclude_region_snp_,
                                 region.exclude_region_snp_, region.exclude_region_snp_kb_);
    }
    if (error.empty()) {
        error = region_bp_error(used, "--extract-region-bp", values.extract_region_bp_,
                                region.extract_region_chr_, region.extract_region_bp_,
                                region.extract_region_kb_);
    }
    if (error.empty()) {
        error = region_bp_error(used, "--exclude-region-bp", values.exclude_region_bp_,
                                region.exclude_region_chr_, region.exclude_region_bp_,
                                region.exclude_region_kb_);
    }
    if (!error.empty()) return error;

    int shared_window = 0;
    for (int window : {region.extract_region_snp_kb_, region.exclude_region_snp_kb_,
                       region.extract_region_kb_, region.exclude_region_kb_}) {
        if (window == 0) continue;
        if (shared_window != 0 && window != shared_window) {
            return "all region windows must use the same kb value";
        }
        shared_window = window;
    }
    return "";
}

bool has_region_filter(const CLI::App& used) {
    for (const std::string& flag : {"--extract-snp", "--exclude-snp", "--extract-region-snp",
                                    "--exclude-region-snp", "--extract-region-bp",
                                    "--exclude-region-bp"}) {
        if (given_count(used, flag) > 0) return true;
    }
    return false;
}

void add_dosage_input_options(CLI::App& app, GenotypeInputOptions& input,
                              DosageInputOptions& dosage, DosageOptionValues& values, bool allow_chr_range,
                              bool allow_bgen, bool allow_pgen) {
    auto* source = app.add_option_group(
        "genotype input",
        allow_pgen   ? "exactly one of --bfile, --mbfile, a two-file dosage input, --bgen, --mbgen, "
                       "--pfile, --bpfile, --mpfile or --mbpfile"
        : allow_bgen ? "exactly one of --bfile, --mbfile, a two-file dosage input, --bgen or --mbgen"
                     : "exactly one of --bfile, --mbfile or a two-file dosage input");
    source->add_option("--bfile", input.bfile_, "PLINK binary fileset prefix");
    source->add_option("--mbfile", input.mbfile_, "File of PLINK binary fileset prefixes");
    source->add_option("--dosage-mach", values.mach_, "MACH dosage and information files")
        ->expected(2)
        ->check(CLI::ExistingFile);
    source->add_option("--dosage-mach-gz", values.mach_gz_, "Gzip MACH dosage and information files")
        ->expected(2)
        ->check(CLI::ExistingFile);
    source->add_option("--dosage-beagle", values.beagle_, "BEAGLE dosage and information files")
        ->expected(2)
        ->check(CLI::ExistingFile);
    if (allow_bgen) {
        source->add_option("--bgen", input.bgen_file_, "BGEN version 1.2+ genotype file")
            ->check(CLI::ExistingFile);
        source->add_option("--mbgen", input.mbgen_file_, "File of BGEN filename prefixes")
            ->check(CLI::ExistingFile);
        app.add_option("--sample", input.sample_file_, "Sample information file for BGEN input")
            ->check(CLI::ExistingFile);
    }
    if (allow_pgen) {
        source->add_option("--pfile", input.pfile_, "PLINK2 pgen/pvar/psam prefix");
        source->add_option("--bpfile", input.bpfile_, "Prefix of a fam/bim/pgen fileset");
        source->add_option("--mpfile", input.mpfile_, "File of pgen/pvar/psam prefixes");
        source->add_option("--mbpfile", input.mbpfile_, "File of fam/bim/pgen prefixes");
    }
    source->require_option(1);
    add_genotype_filter_options(app, input, allow_chr_range);
    app.add_option("--imput-rsq", dosage.imput_rsq_, "Filter dosage SNPs below this imputation r^2")
        ->check(CLI::Range(0.0, 1.0));
    app.add_option("--update-imput-rsq", dosage.update_imput_rsq_file_,
                   "File of imputation r^2 values to update")
        ->check(CLI::ExistingFile);
}

void resolve_dosage_input(const DosageOptionValues& values, DosageInputOptions& dosage) {
    const std::vector<std::string>* files = nullptr;
    if (!values.mach_.empty()) {
        dosage.format_ = DosageFormat::Mach;
        files = &values.mach_;
    } else if (!values.mach_gz_.empty()) {
        dosage.format_ = DosageFormat::MachGz;
        files = &values.mach_gz_;
    } else if (!values.beagle_.empty()) {
        dosage.format_ = DosageFormat::Beagle;
        files = &values.beagle_;
    }
    if (files == nullptr) return;
    dosage.dose_file_ = files->at(0);
    dosage.info_file_ = files->at(1);
}

void add_autosome_num_option(CLI::App& app, GenotypeInputOptions& options) {
    app.add_option("--autosome-num", options.autosome_num_, "Number of autosomes")
        ->check(CLI::Range(1, 100));
}

void add_update_sex_option(CLI::App& app, GenotypeInputOptions& options) {
    app.add_option("--update-sex", options.update_sex_file_, "File of individual sexes to update")
        ->check(CLI::ExistingFile);
}

} // namespace cli
