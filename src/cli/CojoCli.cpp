// Parser for the typed `cojo` command tree. It builds a typed
// cli::CojoCommand with CLI11 and never serializes canonical legacy argv.

#include "cli/CojoCli.h"

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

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

// Options accepted by every action: the COJO summary file, the shared runtime
// slice, the genotype input rule (--bfile xor --mbfile), the shared
// data-layer filters with the region filters and the summary-statistics
// frequency check.
void add_shared_options(CLI::App& sub, CojoCommand& command, RegionFilterValues& region_values) {
    sub.add_option("--summary-file", command.summary_file_, "Summary statistics file (.ma format)")
        ->required()
        ->check(CLI::ExistingFile);
    add_out_option(sub, command.runtime_);
    add_genotype_input_options(sub, command.input_);
    add_region_filter_options(sub, command.region_, region_values);
    sub.add_option("--diff-freq", command.frequency_threshold_,
                   "Maximum allele-frequency difference between the summary data and the reference sample")
        ->check(CLI::Range(0.0, 1.0));
    add_threads_option(sub, command.runtime_);
}

} // namespace

CojoParseResult parse_cojo_command(int argc, char* argv[]) {
    CojoParseResult result;
    CojoCommand& command = result.command_;

    CLI::App app{"COJO conditional and joint analysis", "gcta64 cojo"};
    app.require_subcommand(1);

    auto* select = app.add_subcommand("select", "Stepwise, forward or backward COJO model selection");
    std::string method = "stepwise";
    std::vector<std::string> select_genomic_control;
    RegionFilterValues region_values;
    add_shared_options(*select, command, region_values);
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
    add_genomic_control_option(*select, select_genomic_control);

    auto* joint = app.add_subcommand("joint", "Joint analysis of all SNPs in the summary file");
    std::vector<std::string> joint_genomic_control;
    add_shared_options(*joint, command, region_values);
    joint->add_option("--collinearity", command.collinearity_, "Collinearity cutoff")
        ->check(CLI::Range(0.01, 0.99));
    joint->add_option("--window-kb", command.window_kb_, "LD window size in Kb")
        ->check(CLI::Range(100, 100000));
    add_genomic_control_option(*joint, joint_genomic_control);

    auto* cond = app.add_subcommand("cond", "Single-SNP association conditional on a given SNP list");
    std::vector<std::string> cond_genomic_control;
    add_shared_options(*cond, command, region_values);
    cond->add_option("snp-list", command.given_snplist_file_, "File of SNP names to condition on")
        ->required();
    cond->add_option("--collinearity", command.collinearity_, "Collinearity cutoff")
        ->check(CLI::Range(0.01, 0.99));
    cond->add_option("--window-kb", command.window_kb_, "LD window size in Kb")
        ->check(CLI::Range(100, 100000));
    cond->add_option("--conditional-output-p", command.conditional_output_threshold_,
                     "Restrict the .cma.cojo output to p-values below this threshold")
        ->check(CLI::Range(0.0, 1.0));
    add_genomic_control_option(*cond, cond_genomic_control);

    auto* sblup = app.add_subcommand("sblup", "SBLUP effect estimation");
    add_shared_options(*sblup, command, region_values);
    sblup->add_option("lambda", command.sblup_lambda_, "SHRINKAGE parameter lambda")->required();
    sblup->add_option("--window-kb", command.window_kb_, "LD window size in Kb")
        ->check(CLI::Range(100, 100000));

    if (!parse_app_with_help(app, argc, argv, {select, joint, cond, sblup}, result.exit_code_,
                             result.help_text_, result.error_message_)) {
        return result;
    }

    CLI::App* used = nullptr;
    if (!find_parsed_subcommand(
            {select, joint, cond, sblup},
            "cojo requires exactly one action: select, joint, cond <snp-list> or sblup <lambda>",
            used, result.error_message_)) {
        result.exit_code_ = 2;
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
    if (error.empty()) error = validate_maf_options(*used, command.input_);
    if (error.empty()) error = resolve_region_filters(*used, region_values, command.region_);
    // The Range validator cannot see through NaN, so a given threshold is
    // re-checked for finiteness before the range is trusted.
    if (error.empty() && used->get_option("--diff-freq")->count() > 0 &&
        !std::isfinite(command.frequency_threshold_)) {
        error = "--diff-freq must be a finite value in [0, 1]";
    }
    if (error.empty() && (used == select || used == cond) &&
        used->get_option("--conditional-output-p")->count() > 0 &&
        !std::isfinite(command.conditional_output_threshold_)) {
        error = "--conditional-output-p must be a finite value in [0, 1]";
    }
    if (error.empty() && used != sblup) {
        if (used == select) {
            error = parse_genomic_control_option(select_genomic_control, command.genomic_control_,
                                                 command.genomic_control_value_);
        } else if (used == joint) {
            error = parse_genomic_control_option(joint_genomic_control, command.genomic_control_,
                                                 command.genomic_control_value_);
        } else {
            error = parse_genomic_control_option(cond_genomic_control, command.genomic_control_,
                                                 command.genomic_control_value_);
        }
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
