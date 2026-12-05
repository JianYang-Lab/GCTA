// Parser for the migration-period `next cojo` command tree. It builds a typed
// cli::CojoCommand with CLI11 and never serializes canonical legacy argv; the
// legacy raw-flag path of gcta64 stays byte-identical and untouched.

#include "cli/CojoCli.h"

#include <CLI/CLI.hpp>

#include <charconv>
#include <cmath>
#include <string>
#include <vector>

namespace cli {
namespace {

// stepwise/forward share the legacy --cojo-p ceiling; backward accepts the
// wider range because it also covers the legacy --cojo-top-SNPs p=0.5 path.
constexpr double P_CUTOFF_SELECT_MAX = 0.05;

// Options whose "given" state the cross-option rules need.
struct SelectCounters {
    CLI::Option* top_snps_ = nullptr;
    CLI::Option* p_cutoff_ = nullptr;
    CLI::Option* conditional_output_p_ = nullptr;
};

// Options accepted by every action: the required output slice, the genotype
// input rule (--bfile xor --mbfile) and the shared data-layer filters.
void add_shared_options(CLI::App& sub, CojoCommand& command) {
    sub.add_option("--summary-file", command.summary_file_, "Summary statistics file (.ma format)")
        ->required()
        ->check(CLI::ExistingFile);
    sub.add_option("--out", command.out_, "Output prefix")->required();

    auto* input = sub.add_option_group("genotype input", "exactly one of --bfile or --mbfile");
    input->add_option("--bfile", command.bfile_, "PLINK binary fileset prefix");
    input->add_option("--mbfile", command.mbfile_, "File of PLINK binary fileset prefixes");
    input->require_option(1);

    sub.add_option("--keep", command.keep_file_, "File of individuals to keep")
        ->check(CLI::ExistingFile);
    sub.add_option("--remove", command.remove_file_, "File of individuals to remove")
        ->check(CLI::ExistingFile);
    sub.add_option("--extract", command.extract_file_, "File of SNPs to keep")
        ->check(CLI::ExistingFile);
    sub.add_option("--exclude", command.exclude_file_, "File of SNPs to remove")
        ->check(CLI::ExistingFile);
    sub.add_option("--chr", command.chr_, "Restrict to one chromosome")->check(CLI::Range(1, 100));
    sub.add_flag("--autosome", command.autosome_, "Restrict to autosomes");
    sub.add_option("--maf", command.maf_, "Filter SNPs below this MAF threshold")
        ->check(CLI::Range(0.0, 0.5));
    sub.add_option("--max-maf", command.max_maf_, "Filter SNPs above this MAF threshold");
    sub.add_option("--update-ref-allele", command.update_ref_allele_file_,
                   "File of reference alleles to update")
        ->check(CLI::ExistingFile);
    sub.add_option("--update-freq", command.update_freq_file_, "File of allele frequencies to update")
        ->check(CLI::ExistingFile);
    sub.add_option("--threads", command.threads_, "Number of threads")->check(CLI::Range(1, 1000));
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
                                  CojoCommand& command) {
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

} // namespace

CojoParseResult parse_cojo_command(int argc, char* argv[]) {
    CojoParseResult result;
    CojoCommand& command = result.command_;

    CLI::App app{"COJO conditional and joint analysis", "gcta64 next cojo"};
    app.require_subcommand(1);

    auto* select = app.add_subcommand("select", "Stepwise, forward or backward COJO model selection");
    std::string method = "stepwise";
    std::vector<std::string> select_genomic_control;
    add_shared_options(*select, command);
    select->add_option("--method", method, "Selection algorithm: stepwise, forward or backward")
        ->check(CLI::IsMember({"stepwise", "forward", "backward"}));
    SelectCounters select_counters;
    select_counters.top_snps_ = select->add_option("--top-snps", command.top_snps_,
                                                   "Keep at most this many SNPs")
                                     ->check(CLI::Range(1, 10000));
    select_counters.p_cutoff_ = select->add_option("--p-cutoff", command.p_cutoff_,
                                                   "Significance cutoff for the selection step");
    select->add_option("--collinearity", command.collinearity_, "Collinearity cutoff")
        ->check(CLI::Range(0.01, 0.99));
    select->add_option("--window-kb", command.window_kb_, "LD window size in Kb")
        ->check(CLI::Range(100, 100000));
    select_counters.conditional_output_p_ =
        select->add_option("--conditional-output-p", command.conditional_output_threshold_,
                           "Restrict the .cma.cojo output to p-values below this threshold")
            ->check(CLI::Range(0.0, 1.0));
    add_genomic_control(*select, select_genomic_control);

    auto* joint = app.add_subcommand("joint", "Joint analysis of all SNPs in the summary file");
    std::vector<std::string> joint_genomic_control;
    add_shared_options(*joint, command);
    joint->add_option("--collinearity", command.collinearity_, "Collinearity cutoff")
        ->check(CLI::Range(0.01, 0.99));
    joint->add_option("--window-kb", command.window_kb_, "LD window size in Kb")
        ->check(CLI::Range(100, 100000));
    add_genomic_control(*joint, joint_genomic_control);

    auto* cond = app.add_subcommand("cond", "Single-SNP association conditional on a given SNP list");
    std::vector<std::string> cond_genomic_control;
    add_shared_options(*cond, command);
    cond->add_option("snp-list", command.given_snplist_file_, "File of SNP names to condition on")
        ->required();
    cond->add_option("--collinearity", command.collinearity_, "Collinearity cutoff")
        ->check(CLI::Range(0.01, 0.99));
    cond->add_option("--window-kb", command.window_kb_, "LD window size in Kb")
        ->check(CLI::Range(100, 100000));
    cond->add_option("--conditional-output-p", command.conditional_output_threshold_,
                     "Restrict the .cma.cojo output to p-values below this threshold")
        ->check(CLI::Range(0.0, 1.0));
    add_genomic_control(*cond, cond_genomic_control);

    auto* sblup = app.add_subcommand("sblup", "SBLUP effect estimation");
    add_shared_options(*sblup, command);
    sblup->add_option("lambda", command.sblup_lambda_, "SHRINKAGE parameter lambda")->required();
    sblup->add_option("--window-kb", command.window_kb_, "LD window size in Kb")
        ->check(CLI::Range(100, 100000));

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
        for (const CLI::App* sub : {select, joint, cond, sblup}) {
            if (sub->get_option("--help")->count() > 0) helped = sub;
        }
        result.help_text_ = helped->help();
        return result;
    }

    // require_subcommand(1) already rejects zero and multiple actions at the
    // CLI11 layer; this strict count is the typed-side backstop.
    CLI::App* used = nullptr;
    int parsed_actions = 0;
    for (CLI::App* sub : {select, joint, cond, sblup}) {
        if (sub->parsed()) {
            used = sub;
            ++parsed_actions;
        }
    }
    if (parsed_actions != 1 || used == nullptr) {
        result.exit_code_ = 2;
        result.error_message_ =
            "cojo requires exactly one action: select, joint, cond <snp-list> or sblup <lambda>";
        return result;
    }

    std::string error;
    if (used == select) {
        const bool backward = method == "backward";
        if (select_counters.top_snps_->count() > 0 && select_counters.p_cutoff_->count() > 0) {
            error = "select: --top-snps and --p-cutoff are mutually exclusive";
        } else if (backward && select_counters.top_snps_->count() > 0) {
            error = "select: --top-snps is not valid with --method backward; "
                    "the legacy combination is expressed by --p-cutoff 0.5";
        } else if (backward && select_counters.conditional_output_p_->count() > 0) {
            error = "select: --conditional-output-p is not valid with --method backward because "
                    "backward selection does not write a .cma.cojo file";
        } else if (!std::isfinite(command.p_cutoff_) || command.p_cutoff_ <= 0.0 ||
                   command.p_cutoff_ > (backward ? 1.0 : P_CUTOFF_SELECT_MAX)) {
            // The Range validators cannot see through NaN, so the typed
            // post-validation below re-checks every float for finiteness.
            error = backward ? "select: --p-cutoff must be a finite value in (0, 1] for --method backward"
                             : "select: --p-cutoff must be a finite value in (0, 0.05]";
        } else if (method == "forward") {
            command.selection_algorithm_ = 1;
        } else if (method == "backward") {
            command.selection_algorithm_ = 2;
        } else {
            command.selection_algorithm_ = 0;
        }
    } else if (used == sblup &&
               (!std::isfinite(command.sblup_lambda_) || command.sblup_lambda_ < 0.0)) {
        error = "sblup: <lambda> must be a finite value >= 0";
    }
    if (error.empty() && used != sblup && !std::isfinite(command.collinearity_)) {
        error = "--collinearity must be a finite value in [0.01, 0.99]";
    }
    if (error.empty() && used->get_option("--maf")->count() > 0 && !std::isfinite(command.maf_)) {
        error = "--maf must be a finite value in [0, 0.5]";
    }
    if (error.empty() && used->get_option("--max-maf")->count() > 0 &&
        (!std::isfinite(command.max_maf_) || command.max_maf_ <= 0.0)) {
        error = "--max-maf must be a finite value > 0";
    }
    if (error.empty() && (used == select || used == cond) &&
        used->get_option("--conditional-output-p")->count() > 0 &&
        !std::isfinite(command.conditional_output_threshold_)) {
        error = "--conditional-output-p must be a finite value in [0, 1]";
    }
    if (error.empty() && used != sblup) {
        if (used == select) error = genomic_control_error(select_genomic_control, command);
        else if (used == joint) error = genomic_control_error(joint_genomic_control, command);
        else error = genomic_control_error(cond_genomic_control, command);
    }
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    command.action_ = used == select  ? CojoAction::Select
                      : used == joint ? CojoAction::Joint
                      : used == cond  ? CojoAction::Cond
                                      : CojoAction::Sblup;
    result.should_run_ = true;
    return result;
}

} // namespace cli
