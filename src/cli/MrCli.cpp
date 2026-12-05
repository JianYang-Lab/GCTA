// Parser for the migration-period `next gsmr`/`next mtcojo` command tree. It
// builds a typed cli::MrCommand (the shared slices plus the analysis-layer
// MROptions) with CLI11 and never serializes canonical legacy argv; the legacy
// raw-flag path of gcta64 stays byte-identical and untouched.

#include "cli/MrCli.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <string>
#include <vector>

namespace cli {
namespace {

void add_mr_options(CLI::App& app, MrCommand& command, std::vector<double>& heidi_thresholds) {
    MROptions& options = command.options_;
    app.add_option("--ref-ld-chr", options.ref_ld_dir_,
                   "Directory of the chromosome-wise LD score files for the reference sample")
        ->check(CLI::ExistingDirectory);
    app.add_option("--w-ld-chr", options.w_ld_dir_,
                   "Directory of the chromosome-wise LD score files for the regression weights")
        ->check(CLI::ExistingDirectory);
    app.add_option("--diff-freq", options.freq_thresh_,
                   "Maximum allele-frequency difference between the GWAS data and the reference")
        ->check(CLI::Range(0.0, 1.0));
    app.add_option("--gwas-thresh", options.gwas_thresh_,
                   "GWAS p-value threshold for the instrument SNPs")
        ->check(CLI::Range(0.0, 1.0));
    app.add_option("--heidi-thresh", heidi_thresholds,
                   "HEIDI p-value threshold(s): single-SNP, optional multi-SNP; 0 disables")
        ->expected(1, 2);
    app.add_option("--gsmr-ld-fdr", options.ld_fdr_thresh_,
                   "FDR threshold for the LD correlation matrix")
        ->check(CLI::Range(0.0, 1.0));
    app.add_option("--clump-kb", options.clump_wind_size_, "Clumping window size in kb")
        ->check(CLI::Range(0.0, 1e6));
    app.add_option("--clump-r2", options.clump_r2_thresh_,
                   "LD r-squared threshold for the clumping analysis")
        ->check(CLI::Range(0.0, 1.0));
    app.add_option("--snp-min", options.nsnp_gsmr_,
                   "Minimum number of SNP instruments for the HEIDI-outlier analysis")
        ->check(CLI::Range(0, 1000000));
    app.add_flag("--gsmr2-beta", options.gsmr_beta_version_,
                 "Use the beta-based multi-SNP HEIDI test and report its outlier column");
}

bool finite(double value) {
    return std::isfinite(value);
}

std::string validate_common(const CLI::App& app, MrCommand& command,
                            const std::vector<double>& heidi_thresholds) {
    MROptions& options = command.options_;
    // The LD score pair is the legacy required pair: the analysis reads the
    // reference and weight directories together or not at all.
    const CLI::Option* ref_ld = app.get_option("--ref-ld-chr");
    const CLI::Option* w_ld = app.get_option("--w-ld-chr");
    if ((ref_ld->count() == 0) != (w_ld->count() == 0)) {
        return "--ref-ld-chr and --w-ld-chr must be specified together";
    }
    // Every mtCOJO run needs the LD score pair: the workflow estimates the
    // SNP-based heritability and genetic correlations before conditioning,
    // and the legacy path hard-errored without it.
    if (command.action_ == MrAction::Mtcojo && ref_ld->count() == 0) {
        return "mtcojo requires --ref-ld-chr and --w-ld-chr";
    }
    // The Range validators cannot see through NaN, so every given float is
    // re-checked for finiteness before the range is trusted.
    if (!finite(options.freq_thresh_)) return "--diff-freq must be a finite value in [0, 1]";
    if (!finite(options.gwas_thresh_)) return "--gwas-thresh must be a finite value in [0, 1]";
    if (!heidi_thresholds.empty()) {
        for (const double threshold : heidi_thresholds) {
            if (!finite(threshold) || threshold < 0.0 || threshold > 1.0) {
                return "--heidi-thresh values must be finite values in [0, 1]";
            }
        }
        // The legacy resolution: one value sets the single-SNP threshold and
        // also zeroes the multi-SNP threshold when it is 0; two values set
        // both thresholds.
        options.std_heidi_thresh_ = heidi_thresholds[0];
        if (heidi_thresholds.size() == 2) options.global_heidi_thresh_ = heidi_thresholds[1];
        else if (options.std_heidi_thresh_ == 0.0) options.global_heidi_thresh_ = 0.0;
    }
    if (!finite(options.ld_fdr_thresh_)) return "--gsmr-ld-fdr must be a finite value in [0, 1]";
    if (!finite(options.clump_wind_size_)) return "--clump-kb must be a finite value in [0, 1000000]";
    if (!finite(options.clump_r2_thresh_)) return "--clump-r2 must be a finite value in [0, 1]";
    if (app.get_option("--maf")->count() > 0 && !finite(command.input_.maf_)) {
        return "--maf must be a finite value in [0, 0.5]";
    }
    if (app.get_option("--max-maf")->count() > 0 &&
        (!finite(command.input_.max_maf_) || command.input_.max_maf_ <= 0.0 ||
         command.input_.max_maf_ > 0.5)) {
        return "--max-maf must be a finite value in (0, 0.5]";
    }
    if (command.input_.max_maf_ > 0.0 && command.input_.maf_ > command.input_.max_maf_) {
        return "--maf cannot exceed --max-maf";
    }
    return "";
}

} // namespace

MrParseResult parse_mr_command(int argc, char* argv[]) {
    MrParseResult result;
    if (argc < 1) {
        result.exit_code_ = 2;
        result.error_message_ = "MR requires a gsmr or mtcojo command";
        return result;
    }

    const std::string command_word(argv[0]);
    MrCommand& command = result.command_;
    if (command_word == "mtcojo") command.action_ = MrAction::Mtcojo;
    else if (command_word != "gsmr") {
        result.exit_code_ = 2;
        result.error_message_ = "MR requires a gsmr or mtcojo command";
        return result;
    }

    const bool is_gsmr = command.action_ == MrAction::Gsmr;
    CLI::App app{is_gsmr ? "Generalized summary-data-based Mendelian randomization"
                         : "Multi-trait conditional and joint analysis of GWAS summary data",
                 is_gsmr ? "gcta64 next gsmr" : "gcta64 next mtcojo"};
    add_out_option(app, command.runtime_);
    add_genotype_input_options(app, command.input_);
    if (is_gsmr) {
        app.add_option("exposure-list", command.options_.exposure_list_,
                       "File of the exposure GWAS summary data sets")
            ->required()
            ->check(CLI::ExistingFile);
        app.add_option("outcome-list", command.options_.outcome_list_,
                       "File of the outcome GWAS summary data sets")
            ->required()
            ->check(CLI::ExistingFile);
    } else {
        app.add_option("trait-list", command.options_.mtcojo_list_,
                       "File of the target and covariate GWAS summary data sets")
            ->required()
            ->check(CLI::ExistingFile);
        app.add_option("--bxy-file", command.options_.mtcojo_bxy_file_,
                       "File of the external covariate bxy estimates")
            ->check(CLI::ExistingFile);
    }

    std::vector<double> heidi_thresholds;
    add_mr_options(app, command, heidi_thresholds);
    if (is_gsmr) {
        app.add_option("--direction", command.options_.gsmr_direction_,
                       "GSMR direction: 0 forward, 1 reverse, 2 bidirectional")
            ->check(CLI::Range(0, 2));
        app.add_option("--sample-overlap", command.options_.gsmr_so_alg_,
                       "Estimate the sample overlap: 0 LD score regression, 1 SNP-effect correlation")
            ->check(CLI::Range(0, 1));
        app.add_flag("--effect-plot", command.options_.effect_plot_,
                     "Save the SNP instruments and effects for the effect plots");
    }
    add_threads_option(app, command.runtime_);

    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        result.exit_code_ = error.get_exit_code();
        if (result.exit_code_ == 0) result.help_text_ = app.help();
        else {
            result.exit_code_ = 2;
            result.error_message_ = error.what();
        }
        return result;
    }

    command.options_.out_ = command.runtime_.out_;
    std::string error = validate_common(app, command, heidi_thresholds);
    if (error.empty() && is_gsmr) {
        // The legacy path read the LD score pair only for the LDSC sample
        // overlap (--gsmr-so 0) and silently ignored it otherwise, and the
        // LDSC reading hard-errored without the pair. The new CLI rejects the
        // three useless combinations at parse time instead.
        const bool has_ld_scores = app.get_option("--ref-ld-chr")->count() > 0;
        const bool ldsc_overlap = command.options_.gsmr_so_alg_ == 0;
        if (ldsc_overlap && !has_ld_scores) {
            error = "--sample-overlap 0 requires --ref-ld-chr and --w-ld-chr";
        } else if (has_ld_scores && !ldsc_overlap) {
            error = "--ref-ld-chr and --w-ld-chr require --sample-overlap 0";
        }
    }
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    // The LD score readers append the trailing slash of the legacy path.
    command.maf_given_ = app.get_option("--maf")->count() > 0;
    command.max_maf_given_ = app.get_option("--max-maf")->count() > 0;
    if (!command.options_.ref_ld_dir_.empty() && command.options_.ref_ld_dir_.back() != '/') {
        command.options_.ref_ld_dir_ += '/';
    }
    if (!command.options_.w_ld_dir_.empty() && command.options_.w_ld_dir_.back() != '/') {
        command.options_.w_ld_dir_ += '/';
    }
    command.options_.gsmr_beta_version_ = command.options_.gsmr_beta_version_ != 0;
    result.should_run_ = true;
    return result;
}

} // namespace cli
