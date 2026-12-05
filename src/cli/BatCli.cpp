// Parser for the migration-period `next fastbat|mbat|acat` command trees. It
// builds a typed cli::BatCommand with CLI11 and never serializes canonical
// legacy argv; the legacy raw-flag path of gcta64 stays byte-identical and
// untouched.

#include "cli/BatCli.h"

#include <CLI/CLI.hpp>

#include <charconv>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace cli {
namespace {

// The shared fastbat/mbat slice: the required output prefix, the genotype
// input rule (--bfile xor --mbfile), the shared data-layer filters and the
// thread override. ACAT does not use any of these.
void add_bat_shared_options(CLI::App& sub, BatCommand& command) {
    add_out_option(sub, command.runtime_);
    add_genotype_input_options(sub, command.input_);
    add_threads_option(sub, command.runtime_);
}

// LD pruning cutoff as an r-squared value; the runner takes the square root
// like the legacy --fastBAT-ld-cutoff option, which rejects values whose
// square root falls to 0.1 or below.
void add_ld_cutoff_option(CLI::App& sub, BatCommand& command) {
    sub.add_option("--ld-cutoff", command.ld_rsq_cutoff_,
                   "Discard SNPs with LD r-squared above this cutoff before the analysis");
}

// Genomic control takes exactly one value, the 'auto' spelling or a finite
// number in [1, 10]; a bare flag is a usage error like any other missing
// argument.
void add_genomic_control(CLI::App& sub, std::vector<std::string>& genomic_control) {
    sub.add_option("--genomic-control", genomic_control,
                   "Genomic control: 'auto' or a finite value in [1, 10]")
        ->expected(1);
}

std::string genomic_control_error(const std::vector<std::string>& genomic_control,
                                  BatCommand& command) {
    if (genomic_control.empty()) return "";
    const std::string& value = genomic_control.front();
    if (value == "auto") {
        command.genomic_control_ = true;
        command.genomic_control_value_ = -1.0;
        return "";
    }
    // from_chars with full consumption: unlike std::stod it has no locale
    // detour, and the finite check rejects the NaN/Inf spellings it accepts.
    double parsed = 0.0;
    const char* first = value.data();
    const char* last = first + value.size();
    const std::from_chars_result result = std::from_chars(first, last, parsed);
    if (result.ec != std::errc() || result.ptr != last || !std::isfinite(parsed) ||
        parsed < 1.0 || parsed > 10.0) {
        return "--genomic-control must be 'auto' or a finite value in [1, 10]";
    }
    command.genomic_control_ = true;
    command.genomic_control_value_ = parsed;
    return "";
}

std::string shared_float_error(CLI::App& used, const BatCommand& command) {
    if (used.get_option("--maf")->count() > 0 &&
        (!std::isfinite(command.input_.maf_) || command.input_.maf_ < 0.0 || command.input_.maf_ > 0.5)) {
        return "--maf must be a finite value in [0, 0.5]";
    }
    if (used.get_option("--max-maf")->count() > 0 &&
        (!std::isfinite(command.input_.max_maf_) || command.input_.max_maf_ <= 0.0)) {
        return "--max-maf must be a finite value > 0";
    }
    return "";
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
                 "gcta64 next " + family};
    CLI::App* gene = nullptr;
    CLI::App* set = nullptr;
    CLI::App* segment = nullptr;
    std::vector<std::string> genomic_control;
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
        app.add_option("--out", command.runtime_.out_, "Exact output CSV file name, not a prefix")
            ->required();
        app.add_option("--max-maf", command.max_maf_, "Aggregate only SNPs with AF at or below this threshold");
        app.add_option("--min-mac", command.min_mac_, "Aggregate only SNPs with at least this minor allele count")
            ->check(CLI::Range(0, std::numeric_limits<int>::max()));
        app.add_option("--wind", command.window_size_, "Extend every gene by this many base pairs on each side")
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
        add_bat_shared_options(*gene, command);
        gene->add_option("--window-kb", command.window_kb_, "LD window size in Kb")->check(CLI::Range(0, 1000));
        add_ld_cutoff_option(*gene, command);
        add_genomic_control(*gene, genomic_control);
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
        add_bat_shared_options(*set, command);
        add_ld_cutoff_option(*set, command);
        add_genomic_control(*set, genomic_control);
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
            add_bat_shared_options(*segment, command);
            add_ld_cutoff_option(*segment, command);
            add_genomic_control(*segment, genomic_control);
            segment->add_flag("--write-snpset", command.write_snpset_, "Write the retained SNPs of every gene/set");
        }
    }

    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        result.should_run_ = false;
        result.exit_code_ = error.get_exit_code();
        if (result.exit_code_ != 0) {
            result.exit_code_ = 2;
            result.error_message_ = error.what();
            return result;
        }
        // The help flag is inherited by every action; report the help of the
        // action that asked for it, or of the command tree itself.
        const CLI::App* helped = &app;
        for (const CLI::App* sub : {gene, set, segment}) {
            if (sub != nullptr && sub->get_option("--help")->count() > 0) helped = sub;
        }
        result.help_text_ = helped->help();
        return result;
    }

    // require_subcommand(1) already rejects zero and multiple actions at the
    // CLI11 layer; this strict count is the typed-side backstop.
    CLI::App* used = &app;
    int parsed_actions = 1;
    if (!acat) {
        used = nullptr;
        parsed_actions = 0;
        for (CLI::App* sub : {gene, set, segment}) {
            if (sub != nullptr && sub->parsed()) {
                used = sub;
                ++parsed_actions;
            }
        }
        if (parsed_actions != 1 || used == nullptr) {
            result.exit_code_ = 2;
            result.error_message_ = fastbat ? "fastbat requires exactly one action: gene <ma> <gene-list>, "
                                              "set <ma> <set-list> or segment <ma> [size]"
                                            : "mbat requires exactly one action: gene <ma> <gene-list> "
                                              "or set <ma> <set-list>";
            return result;
        }
    }

    std::string error;
    if (!acat) {
        // The shared filters default to "off"; only reject the NaN/Inf and
        // out-of-range spellings when the option is actually given.
        if (used->get_option("--maf")->count() > 0 || used->get_option("--max-maf")->count() > 0) {
            error = shared_float_error(*used, command);
        }
        if (error.empty() && used->get_option("--ld-cutoff")->count() > 0 &&
            (!std::isfinite(command.ld_rsq_cutoff_) || command.ld_rsq_cutoff_ <= 0.01)) {
            error = "--ld-cutoff must be a finite value > 0.01";
        }
        if (error.empty() && mbat && used->get_option("--svd-gamma")->count() > 0 &&
            (!std::isfinite(command.svd_gamma_) || command.svd_gamma_ <= 0.8)) {
            error = "--svd-gamma must be a finite value > 0.8";
        }
        if (error.empty()) error = genomic_control_error(genomic_control, command);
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
