// Parser for the typed `ld` command tree. It builds a typed cli::LdCommand
// with CLI11 and never serializes canonical legacy argv.

#include "cli/LdCli.h"

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace cli {
namespace {

// Registration of one `ld blocks` action: the snplist positional plus the
// bfile-xor-mbfile input rule; dosage inputs are not accepted.
CLI::App* add_blocks(CLI::App& app, LdCommand& command, RegionFilterValues& region_values) {
    auto* blocks = app.add_subcommand("blocks", "Estimate LD block boundaries from an SNP list");
    add_out_option(*blocks, command.runtime_);
    blocks->add_option("snp-list", command.snplist_file_, "File of SNP names to partition into LD blocks")
        ->required()
        ->check(CLI::ExistingFile);
    add_genotype_input_options(*blocks, command.input_);
    add_region_filter_options(*blocks, command.region_, region_values);
    add_autosome_num_option(*blocks, command.input_);
    add_threads_option(*blocks, command.runtime_);
    blocks->add_option("--window-kb", command.window_kb_, "LD window size in kb")
        ->check(CLI::Range(1.0, 20000.0));
    blocks->add_option("--alpha", command.alpha_, "Significance level for the LD block boundaries");
    blocks->add_flag("--include-q", command.include_q_, "Report the Q statistic of each block");
    return blocks;
}

// Registration of one `ld prune` action: the r^2 positional plus the dosage
// capable input rule.
CLI::App* add_prune(CLI::App& app, LdCommand& command, DosageOptionValues& values,
                    RegionFilterValues& region_values) {
    auto* prune = app.add_subcommand("prune", "Prune SNPs by pairwise LD r^2");
    add_out_option(*prune, command.runtime_);
    prune->add_option("rsq", command.prune_rsq_, "Pairwise r^2 cutoff in [0.0001, 0.9999]")
        ->required()
        ->check(CLI::Range(0.0001, 0.9999));
    add_dosage_input_options(*prune, command.input_, command.dosage_, values);
    add_region_filter_options(*prune, command.region_, region_values);
    add_autosome_num_option(*prune, command.input_);
    add_threads_option(*prune, command.runtime_);
    prune->add_option("--window-kb", command.window_kb_, "LD window size in kb")
        ->check(CLI::Range(1.0, 20000.0));
    prune->add_option("--device", command.device_, "Compute device for LD pruning: cpu, cuda or metal")
        ->check(CLI::IsMember({"cpu", "cuda", "metal"}));
    prune->add_option("--gpu-id", command.gpu_id_, "GPU device index (used with --device cuda or metal)")
        ->check(CLI::NonNegativeNumber);
    return prune;
}

// Registration of one `ld score` action: per-SNP mean r^2 LD scores.
CLI::App* add_score(CLI::App& app, LdCommand& command, DosageOptionValues& values,
                    RegionFilterValues& region_values) {
    auto* score = app.add_subcommand("score", "Compute per-SNP LD scores (mean r^2)");
    add_out_option(*score, command.runtime_);
    add_dosage_input_options(*score, command.input_, command.dosage_, values);
    add_region_filter_options(*score, command.region_, region_values);
    add_autosome_num_option(*score, command.input_);
    add_threads_option(*score, command.runtime_);
    score->add_option("--window-kb", command.window_kb_, "LD window size in kb")
        ->check(CLI::Range(1.0, 20000.0));
    score->add_option("--rsq-cutoff", command.rsq_cutoff_, "Ignore SNP pairs below this r^2")
        ->check(CLI::Range(0.0, 1.0));
    score->add_flag("--adjust", command.adjust_, "Adjust LD scores for the sample size");
    score->add_flag("--dominance", command.dominance_, "Code genotypes for dominance effects");
    score->add_option("--device", command.device_, "Compute device for LD score calculation: cpu, cuda or metal")
        ->check(CLI::IsMember({"cpu", "cuda", "metal"}));
    score->add_option("--gpu-id", command.gpu_id_, "GPU device index (used with --device cuda or metal)")
        ->check(CLI::NonNegativeNumber);
    return score;
}

// Registration of one `ld score-multi` action: multi-component LD scores over
// the SNP sets listed in the set-list positional.
CLI::App* add_score_multi(CLI::App& app, LdCommand& command, DosageOptionValues& values,
                          RegionFilterValues& region_values) {
    auto* score_multi = app.add_subcommand("score-multi", "Compute multi-set LD scores over SNP sets");
    add_out_option(*score_multi, command.runtime_);
    score_multi->add_option("set-list", command.set_list_file_, "File of per-set SNP list filenames")
        ->required()
        ->check(CLI::ExistingFile);
    add_dosage_input_options(*score_multi, command.input_, command.dosage_, values);
    add_region_filter_options(*score_multi, command.region_, region_values);
    add_autosome_num_option(*score_multi, command.input_);
    add_threads_option(*score_multi, command.runtime_);
    score_multi->add_option("--window-kb", command.window_kb_, "LD window size in kb")
        ->check(CLI::Range(1.0, 20000.0));
    score_multi->add_option("--rsq-cutoff", command.rsq_cutoff_, "Ignore SNP pairs below this r^2")
        ->check(CLI::Range(0.0, 1.0));
    score_multi->add_flag("--adjust", command.adjust_, "Adjust LD scores for the sample size");
    score_multi->add_flag("--dominance", command.dominance_, "Code genotypes for dominance effects");
    return score_multi;
}

// Registration of one `ld score-region` action: regional LD scores over fixed
// size segments. The optional size positional defaults to 200 kb; the input is
// exactly one of --bfile, --mbfile or --score-file, never a dosage input.
CLI::App* add_score_region(CLI::App& app, LdCommand& command,
                           RegionFilterValues& region_values) {
    auto* score_region = app.add_subcommand("score-region", "Compute regional LD scores over fixed-size segments");
    add_out_option(*score_region, command.runtime_);
    score_region->add_option("size", command.segment_kb_, "Segment size in kb, at least 10")
        ->check(CLI::Range(10, std::numeric_limits<int>::max() / 1000));
    auto* source = score_region->add_option_group(
        "genotype input", "exactly one of --bfile, --mbfile or --score-file");
    source->add_option("--bfile", command.input_.bfile_, "PLINK binary fileset prefix");
    source->add_option("--mbfile", command.input_.mbfile_, "File of PLINK binary fileset prefixes");
    source->add_option("--score-file", command.score_file_,
                       "Per-SNP LD score file to aggregate, instead of genotype data")
        ->check(CLI::ExistingFile);
    source->require_option(1);
    add_genotype_filter_options(*score_region, command.input_);
    add_region_filter_options(*score_region, command.region_, region_values);
    add_autosome_num_option(*score_region, command.input_);
    add_threads_option(*score_region, command.runtime_);
    score_region->add_option("--window-kb", command.window_kb_, "LD window size in kb")
        ->check(CLI::Range(1.0, 20000.0));
    score_region->add_option("--rsq-cutoff", command.rsq_cutoff_, "Ignore SNP pairs below this r^2")
        ->check(CLI::Range(0.0, 1.0));
    score_region->add_flag("--adjust", command.adjust_, "Adjust LD scores for the sample size");
    score_region->add_flag("--dominance", command.dominance_, "Code genotypes for dominance effects");
    return score_region;
}

// Registration of one `ld max-rsq` action: maximum pairwise LD r^2 per SNP.
CLI::App* add_max_rsq(CLI::App& app, LdCommand& command, DosageOptionValues& values,
                      RegionFilterValues& region_values) {
    auto* max_rsq = app.add_subcommand("max-rsq", "Compute the maximum pairwise LD r^2 of each SNP");
    add_out_option(*max_rsq, command.runtime_);
    add_dosage_input_options(*max_rsq, command.input_, command.dosage_, values);
    add_region_filter_options(*max_rsq, command.region_, region_values);
    add_autosome_num_option(*max_rsq, command.input_);
    add_threads_option(*max_rsq, command.runtime_);
    max_rsq->add_option("--window-kb", command.window_kb_, "LD window size in kb")
        ->check(CLI::Range(1.0, 20000.0));
    max_rsq->add_option("--rsq-cutoff", command.rsq_cutoff_, "Ignore SNP pairs below this r^2")
        ->check(CLI::Range(0.0, 1.0));
    max_rsq->add_flag("--adjust", command.adjust_, "Adjust LD scores for the sample size");
    max_rsq->add_flag("--dominance", command.dominance_, "Code genotypes for dominance effects");
    return max_rsq;
}

// Registration of one `ld matrix` action: the pairwise LD matrix of the v2 LD
// module. The window is an integer kb with 0 selecting the whole chromosome;
// --r and --r2 are mutually exclusive and default to r.
CLI::App* add_matrix(CLI::App& app, LdCommand& command) {
    auto* matrix = app.add_subcommand("matrix", "Write the pairwise LD matrix to <out>.zld");
    add_out_option(*matrix, command.runtime_);
    add_genotype_input_options(*matrix, command.input_);
    add_autosome_num_option(*matrix, command.input_);
    add_threads_option(*matrix, command.runtime_);
    matrix->add_option("--window-kb", command.matrix_window_kb_,
                       "LD window size in kb, 0 for the whole chromosome window")
        ->check(CLI::Range(0, std::numeric_limits<int>::max() / 1000));
    auto* value = matrix->add_option_group("output value", "at most one of --r or --r2; r is the default");
    value->add_flag("--r", command.r_, "Output the correlation coefficient r (default)");
    value->add_flag("--r2", command.r2_, "Output the squared correlation r^2");
    value->require_option(0, 1);
    matrix->add_option("--device", command.device_, "Compute device for LD matrix construction: cpu, cuda or metal")
        ->check(CLI::IsMember({"cpu", "cuda", "metal"}));
    matrix->add_option("--gpu-id", command.gpu_id_, "GPU device index (used with --device cuda or metal)")
        ->check(CLI::NonNegativeNumber);
    return matrix;
}

// Finiteness re-checks for the given float options: the Range validators
// cannot see through NaN.
std::string float_error(const CLI::App& used, const LdCommand& command) {
    std::string error = non_finite_error(used.get_option_no_throw("--window-kb"),
                                         "--window-kb must be a finite value in [1, 20000]",
                                         command.window_kb_);
    if (error.empty() && given_count(used, "--alpha") > 0 &&
        (!std::isfinite(command.alpha_) || command.alpha_ <= 0.0)) {
        error = "--alpha must be a finite value > 0";
    }
    if (error.empty()) {
        error = non_finite_error(used.get_option_no_throw("--rsq-cutoff"),
                                 "--rsq-cutoff must be a finite value in [0, 1]",
                                 command.rsq_cutoff_);
    }
    if (error.empty()) error = validate_maf_options(used, command.input_);
    if (error.empty()) {
        error = non_finite_error(used.get_option_no_throw("--imput-rsq"),
                                 "--imput-rsq must be a finite value in [0, 1]",
                                 command.dosage_.imput_rsq_);
    }
    if (error.empty()) {
        error = non_finite_error(used.get_option_no_throw("rsq"),
                                 "prune: <rsq> must be a finite value in [0.0001, 0.9999]",
                                 command.prune_rsq_);
    }
    return error;
}

// With --score-file the per-SNP LD scores replace the genotype data, so every
// genotype-layer option is a silent no-op there and must be rejected. Only
// --dominance stays valid because the segment writer still picks the
// dominance output suffix from it.
std::string score_file_error(const CLI::App& used) {
    if (given_count(used, "--score-file") == 0) return "";
    for (const std::string name : {"--window-kb", "--rsq-cutoff", "--adjust", "--keep", "--remove",
                                   "--extract", "--exclude", "--chr", "--autosome", "--autosome-num", "--maf",
                                   "--max-maf", "--update-ref-allele", "--update-freq", "--extract-snp",
                                   "--exclude-snp", "--extract-region-snp", "--exclude-region-snp",
                                   "--extract-region-bp", "--exclude-region-bp"}) {
        if (given_count(used, name) > 0) {
            return name + " is not valid with --score-file: the per-SNP LD score input "
                          "replaces the genotype data";
        }
    }
    return "";
}

// Resolves the typed input source from the raw slices; the CLI11 layer has
// already enforced that exactly one source was given.
LdInputSource resolve_input_source(const LdCommand& command, const DosageOptionValues& values) {
    if (!values.mach_.empty()) return LdInputSource::DosageMach;
    if (!values.mach_gz_.empty()) return LdInputSource::DosageMachGz;
    if (!values.beagle_.empty()) return LdInputSource::DosageBeagle;
    if (!command.input_.bfile_.empty()) return LdInputSource::Bfile;
    if (!command.input_.mbfile_.empty()) return LdInputSource::Mbfile;
    return LdInputSource::ScoreFile;
}

} // namespace

LdParseResult parse_ld_command(int argc, char* argv[]) {
    LdParseResult result;
    LdCommand& command = result.command_;

    CLI::App app{"LD structure analyses: blocks, pruning, LD scores and the LD matrix", "gcta64 ld"};
    app.require_subcommand(1);

    DosageOptionValues values;
    RegionFilterValues region_values;
    auto* blocks = add_blocks(app, command, region_values);
    auto* prune = add_prune(app, command, values, region_values);
    auto* score = add_score(app, command, values, region_values);
    auto* score_multi = add_score_multi(app, command, values, region_values);
    auto* score_region = add_score_region(app, command, region_values);
    auto* max_rsq = add_max_rsq(app, command, values, region_values);
    auto* matrix = add_matrix(app, command);

    if (!parse_app_with_help(app, argc, argv, {blocks, prune, score, score_multi, score_region, max_rsq, matrix},
                             result.exit_code_, result.help_text_, result.error_message_)) {
        return result;
    }

    CLI::App* used = nullptr;
    if (!find_parsed_subcommand(
            {blocks, prune, score, score_multi, score_region, max_rsq, matrix},
            "ld requires exactly one action: blocks <snp-list>, prune <rsq>, "
            "score, score-multi <set-list>, score-region [size], max-rsq or matrix",
            used, result.error_message_)) {
        result.exit_code_ = 2;
        return result;
    }

    resolve_dosage_input(values, command.dosage_);
    std::string error = resolve_region_filters(*used, region_values, command.region_);
    if (error.empty() && !command.dosage_.dose_file_.empty()) {
        // The dosage reader applies the single-SNP pair only; the region
        // windows belong to the PLINK marker table.
        for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp",
                                        "--extract-region-bp", "--exclude-region-bp"}) {
            if (given_count(*used, flag) > 0) {
                error = flag + " is not valid with dosage input";
                break;
            }
        }
    }
    if (error.empty()) error = float_error(*used, command);
    if (error.empty()) error = validate_dosage_filters(*used, values);
    if (error.empty()) error = score_file_error(*used);
    if (error.empty() && (used == matrix || used == score || used == prune) && given_count(*used, "--gpu-id") > 0 &&
        command.device_ != "cuda" && command.device_ != "metal") {
        error = "--gpu-id requires --device cuda or --device metal";
    }
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    // v2 Geno treats explicit --maf 0 differently from omission, and matrix
    // must not translate the default max_maf_=0 into an explicit option.
    command.maf_given_ = given_count(*used, "--maf") > 0;
    command.max_maf_given_ = given_count(*used, "--max-maf") > 0;

    command.action_ = used == blocks         ? LdAction::Blocks
                      : used == prune        ? LdAction::Prune
                      : used == score        ? LdAction::Score
                      : used == score_multi  ? LdAction::ScoreMulti
                      : used == score_region ? LdAction::ScoreRegion
                      : used == max_rsq      ? LdAction::MaxRsq
                                             : LdAction::Matrix;
    command.input_source_ = resolve_input_source(command, values);
    result.should_run_ = true;
    return result;
}

} // namespace cli
