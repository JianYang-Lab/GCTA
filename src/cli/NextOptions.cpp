// Shared typed option slices for the typed command families and their
// CLI11 registration helpers. Pure registration: no logger, no thread state,
// no data files; the legacy raw-flag path of gcta64 stays byte-identical and
// untouched.

#include "cli/NextOptions.h"

#include <CLI/CLI.hpp>

namespace cli {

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
