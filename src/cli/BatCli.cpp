// Parser for the typed `fastbat|mbat|acat` command trees. It builds a typed
// cli::BatCommand with CLI11 and never serializes canonical legacy argv.

#include "cli/BatCli.h"

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace cli {
namespace {

// The shared fastbat/mbat slice: the required output prefix, the genotype
// input rule (--bfile xor --mbfile), the shared data-layer filters, the
// summary-statistics frequency check and the thread override. ACAT does not
// use any of these.
void add_bat_shared_options(CLI::App& sub, BatCommand& command, RegionFilterValues& region_values) {
    add_out_option(sub, command.runtime_);
    add_genotype_input_options(sub, command.input_);
    add_region_filter_options(sub, command.region_, region_values);
    sub.add_option("--diff-freq", command.frequency_threshold_,
                   "Maximum allele-frequency difference between the summary data and the reference sample")
        ->check(CLI::Range(0.0, 1.0));
    add_threads_option(sub, command.runtime_);
}

// LD pruning cutoff as an r-squared value; the runner takes the square root
// like the legacy --fastBAT-ld-cutoff option, which rejects values whose
// square root falls to 0.1 or below.
void add_ld_cutoff_option(CLI::App& sub, BatCommand& command) {
    sub.add_option("--ld-cutoff", command.ld_rsq_cutoff_,
                   "Discard SNPs with LD r-squared above this cutoff before the analysis");
}

} // namespace

BatParseResult parse_bat_command(int argc, char* argv[]) {
    BatParseResult result;
    BatCommand& command = result.command_;
    const std::string family = argc > 0 ? argv[0] : "";
    const bool fastbat = family == "fastbat";
    const bool mbat = family == "mbat";
    const bool acat = family == "acat";
    if (!fastbat && !mbat && !acat) {
        result.exit_code_ = 2;
        result.error_message_ = "expected fastbat, mbat or acat";
        return result;
    }

    CLI::App app{fastbat ? "fastBAT gene-based and set-based association tests"
                 : mbat  ? "mBAT-combo gene-based and set-based association tests"
                         : "ACAT gene-based aggregation of summary-statistic p-values",
                 "gcta64 " + family};
    CLI::App* gene = nullptr;
    CLI::App* set = nullptr;
    CLI::App* segment = nullptr;
    std::vector<std::string> genomic_control;
    RegionFilterValues region_values;
    if (acat) {
        // ACAT aggregates summary p-values only: it takes no genotype input,
        // no threads, and its --out is the exact output file name.
        command.action_ = BatAction::Acat;
        app.add_option("--gene-list", command.gene_list_file_, "Gene list file (chr, start, end, gene)")
            ->required()
            ->check(CLI::ExistingFile);
        app.add_option("--snp-list", command.snp_list_file_, "Summary SNP list file")
            ->required()
            ->check(CLI::ExistingFile);
        app.add_option("--out,--out-file", command.runtime_.out_,
                       "Exact output CSV file name, not a prefix")
            ->required();
        app.add_option("--max-maf", command.max_maf_, "Aggregate only SNPs with AF at or below this threshold");
        app.add_option("--min-mac", command.min_mac_, "Aggregate only SNPs with at least this minor allele count")
            ->check(CLI::Range(0, std::numeric_limits<int>::max()));
        app.add_option("--window-bp,--wind", command.window_size_,
                       "Extend every gene by this many base pairs on each side")
            ->check(CLI::Range(0, std::numeric_limits<int>::max()));
    } else {
        app.require_subcommand(1);

        gene = app.add_subcommand("gene", "Gene-based association test over an annotated gene list");
        gene->add_option("ma", command.summary_file_, "Summary statistics file (.ma format)")
            ->required()
            ->check(CLI::ExistingFile);
        gene->add_option("gene-list", command.gene_annotation_file_, "File of chr, start, end and gene name")
            ->required()
            ->check(CLI::ExistingFile);
        add_bat_shared_options(*gene, command, region_values);
        gene->add_option("--window-kb", command.window_kb_, "LD window size in Kb")->check(CLI::Range(0, 1000));
        add_ld_cutoff_option(*gene, command);
        add_genomic_control_option(*gene, genomic_control);
        gene->add_flag("--write-snpset", command.write_snpset_, "Write the retained SNPs of every gene/set");
        if (mbat) {
            gene->add_option("--svd-gamma", command.svd_gamma_,
                             "Cumulative eigenvalue share kept by the mBAT SVD truncation");
            gene->add_flag("--print-all-p", command.print_all_p_, "Also report the fastBAT columns");
        }

        set = app.add_subcommand("set", "Set-based association test over a SNP set list");
        set->add_option("ma", command.summary_file_, "Summary statistics file (.ma format)")
            ->required()
            ->check(CLI::ExistingFile);
        set->add_option("set-list", command.snpset_file_, "File of named SNP sets ending with END")
            ->required()
            ->check(CLI::ExistingFile);
        add_bat_shared_options(*set, command, region_values);
        add_ld_cutoff_option(*set, command);
        add_genomic_control_option(*set, genomic_control);
        set->add_flag("--write-snpset", command.write_snpset_, "Write the retained SNPs of every gene/set");
        if (mbat) {
            set->add_option("--svd-gamma", command.svd_gamma_,
                            "Cumulative eigenvalue share kept by the mBAT SVD truncation");
            set->add_flag("--print-all-p", command.print_all_p_, "Also report the fastBAT columns");
        }

        if (fastbat) {
            segment = app.add_subcommand("segment", "fastBAT analysis over genomic segments");
            segment->add_option("ma", command.summary_file_, "Summary statistics file (.ma format)")
                ->required()
                ->check(CLI::ExistingFile);
            segment->add_option("size", command.segment_size_kb_, "Segment size in Kb")->check(CLI::Range(10, 10000));
            add_bat_shared_options(*segment, command, region_values);
            add_ld_cutoff_option(*segment, command);
            add_genomic_control_option(*segment, genomic_control);
            segment->add_flag("--write-snpset", command.write_snpset_, "Write the retained SNPs of every gene/set");
        }
    }

    if (!parse_app_with_help(app, argc, argv, {gene, set, segment}, result.exit_code_,
                             result.help_text_, result.error_message_)) {
        return result;
    }

    CLI::App* used = &app;
    if (!acat) {
        const std::string family_error =
            fastbat ? "fastbat requires exactly one action: gene <ma> <gene-list>, "
                      "set <ma> <set-list> or segment <ma> [size]"
                    : "mbat requires exactly one action: gene <ma> <gene-list> "
                      "or set <ma> <set-list>";
        if (!find_parsed_subcommand({gene, set, segment}, family_error, used,
                                    result.error_message_)) {
            result.exit_code_ = 2;
            return result;
        }
    }

    std::string error;
    if (!acat) {
        // The shared filters default to "off"; only reject the NaN/Inf and
        // out-of-range spellings when the option is actually given.
        error = validate_maf_options(*used, command.input_);
        if (error.empty()) error = resolve_region_filters(*used, region_values, command.region_);
        if (error.empty() && used->get_option("--ld-cutoff")->count() > 0 &&
            (!std::isfinite(command.ld_rsq_cutoff_) || command.ld_rsq_cutoff_ <= 0.01)) {
            error = "--ld-cutoff must be a finite value > 0.01";
        }
        if (error.empty() && mbat && used->get_option("--svd-gamma")->count() > 0 &&
            (!std::isfinite(command.svd_gamma_) || command.svd_gamma_ <= 0.8 || command.svd_gamma_ >= 1.0)) {
            error = "--svd-gamma must be a finite value > 0.8 and < 1";
        }
        if (error.empty() && used->get_option("--diff-freq")->count() > 0 &&
            !std::isfinite(command.frequency_threshold_)) {
            error = "--diff-freq must be a finite value in [0, 1]";
        }
        if (error.empty()) {
            error = parse_genomic_control_option(genomic_control, command.genomic_control_,
                                                 command.genomic_control_value_);
        }
    } else if (app.get_option("--max-maf")->count() > 0 &&
               (!std::isfinite(command.max_maf_) || command.max_maf_ <= 0.0 || command.max_maf_ > 0.5)) {
        error = "--max-maf must be a finite value in (0, 0.5]";
    }
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    if (!acat) {
        command.action_ = used == gene  ? (fastbat ? BatAction::FastBatGene : BatAction::MBatGene)
                          : used == set ? (fastbat ? BatAction::FastBatSet : BatAction::MBatSet)
                                        : BatAction::FastBatSegment;
    }
    result.should_run_ = true;
    return result;
}

} // namespace cli
