// Parser unit tests for the migration-period `next gsmr`/`next mtcojo`
// command tree. The tests only exercise cli::parse_mr_command: every usage
// error must come back as exit code 2 without touching the logger, and help
// must come back as exit code 0, both before any data file is read.

#include "cli/MrCli.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

int failures = 0;
std::filesystem::path directory;
std::string exposure;
std::string outcome;
std::string traits;
std::string bxy;
std::string filter;
std::string missing;
std::string ref_ld;
std::string w_ld;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    ++failures;
    return false;
}

std::vector<char*> make_argv(std::vector<std::string>& tokens) {
    std::vector<char*> argv;
    argv.reserve(tokens.size());
    for (std::string& token : tokens) {
        argv.push_back(token.data());
    }
    return argv;
}

cli::MrParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_mr_command(static_cast<int>(argv.size()), argv.data());
}

std::vector<std::string> gsmr_arguments() {
    return {"gsmr", exposure, outcome, "--bfile", "data", "--out", "out"};
}

std::vector<std::string> mtcojo_arguments() {
    return {"mtcojo", traits, "--bfile", "data", "--ref-ld-chr", ref_ld, "--w-ld-chr", w_ld,
            "--out", "out"};
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

void expect_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::MrParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

void check_defaults() {
    const cli::MrParseResult gsmr = parse(gsmr_arguments());
    if (!check(gsmr.should_run_, "GSMR defaults: parse unexpectedly failed: " + gsmr.error_message_))
        return;
    check(gsmr.command_.action_ == cli::MrAction::Gsmr, "GSMR defaults: wrong action");
    check(gsmr.command_.options_.exposure_list_ == exposure, "GSMR defaults: exposure positional");
    check(gsmr.command_.options_.outcome_list_ == outcome, "GSMR defaults: outcome positional");
    check(gsmr.command_.options_.mtcojo_list_.empty() && gsmr.command_.options_.mtcojo_bxy_file_.empty(),
          "GSMR defaults: no mtCOJO state");
    // The MR thresholds at the scientific defaults of MROptions.
    check(gsmr.command_.options_.freq_thresh_ == 0.2, "GSMR defaults: diff-freq 0.2");
    check(gsmr.command_.options_.gwas_thresh_ == 5e-8, "GSMR defaults: gwas-thresh 5e-8");
    check(gsmr.command_.options_.std_heidi_thresh_ == 0.01, "GSMR defaults: HEIDI 0.01");
    check(gsmr.command_.options_.global_heidi_thresh_ == 0.01, "GSMR defaults: global HEIDI 0.01");
    check(gsmr.command_.options_.ld_fdr_thresh_ == 0.05, "GSMR defaults: gsmr-ld-fdr 0.05");
    check(gsmr.command_.options_.clump_wind_size_ == 10000, "GSMR defaults: clump-kb 10000");
    check(gsmr.command_.options_.clump_r2_thresh_ == 0.05, "GSMR defaults: clump-r2 0.05");
    check(gsmr.command_.options_.nsnp_gsmr_ == 10, "GSMR defaults: snp-min 10");
    check(gsmr.command_.options_.gsmr_direction_ == 0, "GSMR defaults: forward direction");
    check(gsmr.command_.options_.gsmr_so_alg_ == -9, "GSMR defaults: sample overlap off");
    check(gsmr.command_.options_.gsmr_beta_version_ == 0, "GSMR defaults: gsmr2-beta off");
    check(!gsmr.command_.options_.effect_plot_, "GSMR defaults: effect-plot off");
    check(gsmr.command_.options_.ref_ld_dir_.empty() && gsmr.command_.options_.w_ld_dir_.empty(),
          "GSMR defaults: no LD score pair");
    // The shared slices.
    check(gsmr.command_.input_.bfile_ == "data" && gsmr.command_.input_.mbfile_.empty(),
          "GSMR defaults: bfile input");
    check(gsmr.command_.input_.keep_file_.empty() && gsmr.command_.input_.remove_file_.empty() &&
              gsmr.command_.input_.extract_file_.empty() && gsmr.command_.input_.exclude_file_.empty(),
          "GSMR defaults: filters unset");
    check(gsmr.command_.input_.chr_ == 0 && !gsmr.command_.input_.autosome_ &&
              gsmr.command_.input_.maf_ == 0.0 && gsmr.command_.input_.max_maf_ == 0.0,
          "GSMR defaults: marker selectors unset");
    check(gsmr.command_.input_.update_ref_allele_file_.empty() &&
              gsmr.command_.input_.update_freq_file_.empty() &&
              gsmr.command_.input_.update_sex_file_.empty(),
          "GSMR defaults: update files unset");
    check(gsmr.command_.runtime_.out_ == "out", "GSMR defaults: out");
    check(gsmr.command_.runtime_.threads_ == 0, "GSMR defaults: threads follow the environment");
    check(gsmr.command_.options_.out_ == "out", "GSMR defaults: out mapped onto MROptions");

    const cli::MrParseResult mtcojo = parse(mtcojo_arguments());
    if (!check(mtcojo.should_run_,
               "mtCOJO defaults: parse unexpectedly failed: " + mtcojo.error_message_))
        return;
    check(mtcojo.command_.action_ == cli::MrAction::Mtcojo, "mtCOJO defaults: wrong action");
    check(mtcojo.command_.options_.mtcojo_list_ == traits, "mtCOJO defaults: trait positional");
    check(mtcojo.command_.options_.exposure_list_.empty() && mtcojo.command_.options_.outcome_list_.empty(),
          "mtCOJO defaults: no GSMR positionals");
    check(mtcojo.command_.options_.mtcojo_bxy_file_.empty(), "mtCOJO defaults: no external bxy");
    // The mtCOJO run requires the LD score pair, and both keep the trailing
    // slash of the legacy readers.
    check(!mtcojo.command_.options_.ref_ld_dir_.empty() &&
              mtcojo.command_.options_.ref_ld_dir_.back() == '/',
          "mtCOJO defaults: reference LD slash");
    check(!mtcojo.command_.options_.w_ld_dir_.empty() && mtcojo.command_.options_.w_ld_dir_.back() == '/',
          "mtCOJO defaults: weight LD slash");
    check(mtcojo.command_.options_.gsmr_direction_ == 0 && mtcojo.command_.options_.gsmr_so_alg_ == -9 &&
              !mtcojo.command_.options_.effect_plot_,
          "mtCOJO defaults: GSMR-only fields untouched");
}

void check_explicit() {
    const cli::MrParseResult result = parse(extend(
        gsmr_arguments(),
        {"--diff-freq", "0.1", "--gwas-thresh", "1e-6", "--heidi-thresh", "0.02", "0.03",
         "--gsmr-ld-fdr", "0.04", "--clump-kb", "500", "--clump-r2", "0.2", "--snp-min", "7",
         "--direction", "2", "--gsmr2-beta", "--effect-plot", "--keep", filter, "--remove", filter,
         "--extract", filter, "--exclude", filter, "--chr", "3", "--autosome", "--maf", "0.01",
         "--max-maf", "0.4", "--update-ref-allele", filter, "--update-freq", filter,
         "--threads", "4"}));
    if (!check(result.should_run_, "explicit GSMR: parse unexpectedly failed: " + result.error_message_))
        return;
    const MROptions& options = result.command_.options_;
    check(options.freq_thresh_ == 0.1, "explicit GSMR: diff-freq");
    check(options.gwas_thresh_ == 1e-6, "explicit GSMR: gwas-thresh");
    check(options.std_heidi_thresh_ == 0.02 && options.global_heidi_thresh_ == 0.03,
          "explicit GSMR: the two HEIDI thresholds");
    check(options.ld_fdr_thresh_ == 0.04, "explicit GSMR: gsmr-ld-fdr");
    check(options.clump_wind_size_ == 500 && options.clump_r2_thresh_ == 0.2,
          "explicit GSMR: clumping thresholds");
    check(options.nsnp_gsmr_ == 7, "explicit GSMR: snp-min");
    check(options.gsmr_direction_ == 2, "explicit GSMR: bidirectional direction");
    check(options.gsmr_beta_version_ == 1, "explicit GSMR: gsmr2-beta");
    check(options.effect_plot_, "explicit GSMR: effect-plot");
    check(result.command_.input_.keep_file_ == filter && result.command_.input_.remove_file_ == filter,
          "explicit GSMR: sample filters");
    check(result.command_.input_.extract_file_ == filter && result.command_.input_.exclude_file_ == filter,
          "explicit GSMR: marker filters");
    check(result.command_.input_.chr_ == 3 && result.command_.input_.autosome_,
          "explicit GSMR: chromosome selectors");
    check(result.command_.input_.maf_ == 0.01 && result.command_.input_.max_maf_ == 0.4,
          "explicit GSMR: MAF filters");
    check(result.command_.input_.update_ref_allele_file_ == filter &&
              result.command_.input_.update_freq_file_ == filter,
          "explicit GSMR: update files");
    check(result.command_.runtime_.threads_ == 4, "explicit GSMR: threads");

    // The sample-overlap pair: LDSC mode with the LD score pair.
    const cli::MrParseResult overlap = parse(extend(
        gsmr_arguments(), {"--sample-overlap", "0", "--ref-ld-chr", ref_ld, "--w-ld-chr", w_ld}));
    if (check(overlap.should_run_, "explicit GSMR: sample overlap parse failed: " + overlap.error_message_)) {
        check(overlap.command_.options_.gsmr_so_alg_ == 0, "explicit GSMR: LDSC sample overlap");
        check(overlap.command_.options_.ref_ld_dir_.back() == '/', "explicit GSMR: LD slash appended");
    }
    // The SNP-effect correlation mode needs no LD score pair.
    const cli::MrParseResult correlation =
        parse(extend(gsmr_arguments(), {"--sample-overlap", "1"}));
    check(correlation.should_run_ && correlation.command_.options_.gsmr_so_alg_ == 1,
          "explicit GSMR: SNP-effect correlation without LD scores");

    // The HEIDI threshold resolutions of the legacy parser.
    const cli::MrParseResult single = parse(extend(gsmr_arguments(), {"--heidi-thresh", "0.5"}));
    check(single.should_run_ && single.command_.options_.std_heidi_thresh_ == 0.5 &&
              single.command_.options_.global_heidi_thresh_ == 0.01,
          "explicit GSMR: a single nonzero threshold keeps the global default");
    const cli::MrParseResult zero = parse(extend(gsmr_arguments(), {"--heidi-thresh", "0"}));
    check(zero.should_run_ && zero.command_.options_.std_heidi_thresh_ == 0.0 &&
              zero.command_.options_.global_heidi_thresh_ == 0.0,
          "explicit GSMR: a single zero threshold disables both HEIDI tests");

    // The boundary values of every range stay accepted.
    const cli::MrParseResult boundaries =
        parse(extend(gsmr_arguments(), {"--diff-freq", "0", "--gwas-thresh", "1", "--gsmr-ld-fdr",
                                        "1", "--clump-kb", "1000000", "--clump-r2", "0", "--snp-min",
                                        "1000000", "--heidi-thresh", "1"}));
    check(boundaries.should_run_, "explicit GSMR: the range boundaries parse: " + boundaries.error_message_);
    const cli::MrParseResult lower =
        parse(extend(gsmr_arguments(), {"--clump-kb", "0", "--clump-r2", "1", "--snp-min", "0"}));
    check(lower.should_run_, "explicit GSMR: the lower boundaries parse: " + lower.error_message_);

    // The mbfile spelling of the reference panel input.
    const cli::MrParseResult mbfile = parse({"gsmr", exposure, outcome, "--mbfile", "list.txt",
                                             "--out", "out"});
    check(mbfile.should_run_ && mbfile.command_.input_.mbfile_ == "list.txt",
          "explicit GSMR: mbfile input");

    // The mtCOJO command shares the threshold surface and takes --bxy-file.
    const cli::MrParseResult mtcojo = parse(extend(
        mtcojo_arguments(),
        {"--diff-freq", "0.3", "--gwas-thresh", "1e-5", "--heidi-thresh", "0", "0.3", "--gsmr-ld-fdr",
         "0.1", "--clump-kb", "0", "--clump-r2", "0.9", "--snp-min", "5", "--gsmr2-beta", "--bxy-file",
         bxy, "--threads", "4"}));
    if (check(mtcojo.should_run_, "explicit mtCOJO: parse unexpectedly failed: " + mtcojo.error_message_))
        return;
    const MROptions& mtcojo_options = mtcojo.command_.options_;
    check(mtcojo_options.freq_thresh_ == 0.3 && mtcojo_options.gwas_thresh_ == 1e-5,
          "explicit mtCOJO: threshold mapping");
    check(mtcojo_options.std_heidi_thresh_ == 0.0 && mtcojo_options.global_heidi_thresh_ == 0.3,
          "explicit mtCOJO: the two HEIDI thresholds");
    check(mtcojo_options.ld_fdr_thresh_ == 0.1, "explicit mtCOJO: gsmr-ld-fdr");
    check(mtcojo_options.clump_wind_size_ == 0 && mtcojo_options.clump_r2_thresh_ == 0.9,
          "explicit mtCOJO: clumping thresholds");
    check(mtcojo_options.nsnp_gsmr_ == 5, "explicit mtCOJO: snp-min");
    check(mtcojo_options.gsmr_beta_version_ == 1, "explicit mtCOJO: gsmr2-beta");
    check(mtcojo_options.mtcojo_bxy_file_ == bxy, "explicit mtCOJO: external bxy file");
    check(mtcojo.command_.runtime_.threads_ == 4, "explicit mtCOJO: threads");
}

void check_usage_errors() {
    // Positional rules.
    expect_error("missing exposure", {"gsmr", "--bfile", "data", "--out", "out"});
    expect_error("missing outcome", {"gsmr", exposure, "--bfile", "data", "--out", "out"});
    expect_error("missing trait list", {"mtcojo", "--bfile", "data", "--out", "out"});
    expect_error("extra positional", extend(gsmr_arguments(), {"junk"}));
    expect_error("mtcojo extra positional", extend(mtcojo_arguments(), {"junk"}));
    expect_error("missing exposure file", {"gsmr", missing, outcome, "--bfile", "data", "--out", "out"});
    expect_error("missing trait file", {"mtcojo", missing, "--bfile", "data", "--out", "out"});

    // The required shared options.
    expect_error("missing out", {"gsmr", exposure, outcome, "--bfile", "data"});
    expect_error("mtcojo missing out", {"mtcojo", traits, "--bfile", "data"});
    expect_error("missing genotype input", {"gsmr", exposure, outcome, "--out", "out"});
    expect_error("mtcojo missing genotype input", {"mtcojo", traits, "--out", "out"});
    expect_error("both genotype inputs", extend(gsmr_arguments(), {"--mbfile", "list.txt"}));

    // The LD score pair rules.
    expect_error("gsmr one LD directory", extend(gsmr_arguments(), {"--ref-ld-chr", ref_ld}));
    expect_error("mtcojo missing LD pair", {"mtcojo", traits, "--bfile", "data", "--out", "out"});
    expect_error("mtcojo one LD directory", extend(mtcojo_arguments(), {"--w-ld-chr", w_ld}));
    expect_error("missing LD directory", extend(gsmr_arguments(), {"--sample-overlap", "0", "--ref-ld-chr", ref_ld, "--w-ld-chr", missing}));

    // The sample-overlap interactions of the gsmr command.
    expect_error("LDSC without LD scores", extend(gsmr_arguments(), {"--sample-overlap", "0"}));
    expect_error("LD pair without sample overlap",
                 extend(gsmr_arguments(), {"--ref-ld-chr", ref_ld, "--w-ld-chr", w_ld}));
    expect_error("correlation with LD pair",
                 extend(gsmr_arguments(), {"--sample-overlap", "1", "--ref-ld-chr", ref_ld,
                                           "--w-ld-chr", w_ld}));

    // The per-flag ranges.
    expect_error("direction above range", extend(gsmr_arguments(), {"--direction", "3"}));
    expect_error("direction below range", extend(gsmr_arguments(), {"--direction", "-1"}));
    expect_error("sample overlap above range", extend(gsmr_arguments(), {"--sample-overlap", "2"}));
    expect_error("sample overlap below range", extend(gsmr_arguments(), {"--sample-overlap", "-1"}));
    expect_error("snp-min negative", extend(gsmr_arguments(), {"--snp-min", "-1"}));
    expect_error("snp-min above ceiling", extend(gsmr_arguments(), {"--snp-min", "1000001"}));
    expect_error("clump-kb negative", extend(gsmr_arguments(), {"--clump-kb", "-1"}));
    expect_error("clump-kb above ceiling", extend(gsmr_arguments(), {"--clump-kb", "1000001"}));
    expect_error("clump-r2 below range", extend(gsmr_arguments(), {"--clump-r2", "-0.1"}));
    expect_error("clump-r2 above range", extend(gsmr_arguments(), {"--clump-r2", "1.1"}));
    expect_error("diff-freq below range", extend(gsmr_arguments(), {"--diff-freq", "-0.1"}));
    expect_error("diff-freq above range", extend(gsmr_arguments(), {"--diff-freq", "1.1"}));
    expect_error("gwas-thresh below range", extend(gsmr_arguments(), {"--gwas-thresh", "-0.1"}));
    expect_error("gwas-thresh above range", extend(gsmr_arguments(), {"--gwas-thresh", "1.1"}));
    expect_error("gsmr-ld-fdr below range", extend(gsmr_arguments(), {"--gsmr-ld-fdr", "-0.1"}));
    expect_error("gsmr-ld-fdr above range", extend(gsmr_arguments(), {"--gsmr-ld-fdr", "1.1"}));
    expect_error("heidi above range", extend(gsmr_arguments(), {"--heidi-thresh", "1.1"}));
    expect_error("heidi below range", extend(gsmr_arguments(), {"--heidi-thresh", "-0.1"}));
    expect_error("heidi third value",
                 extend(gsmr_arguments(), {"--heidi-thresh", "0.1", "0.2", "0.3"}));
    expect_error("threads zero", extend(gsmr_arguments(), {"--threads", "0"}));
    expect_error("threads above ceiling", extend(gsmr_arguments(), {"--threads", "1001"}));
    expect_error("maf above half", extend(gsmr_arguments(), {"--maf", "0.6"}));
    expect_error("max-maf zero", extend(gsmr_arguments(), {"--max-maf", "0"}));
    expect_error("max-maf above half", extend(gsmr_arguments(), {"--max-maf", "0.6"}));
    expect_error("maf above max-maf", extend(gsmr_arguments(), {"--maf", "0.4", "--max-maf", "0.2"}));
    expect_error("chr zero", extend(gsmr_arguments(), {"--chr", "0"}));
    expect_error("missing keep file", extend(gsmr_arguments(), {"--keep", missing}));
    expect_error("missing bxy file", extend(mtcojo_arguments(), {"--bxy-file", missing}));

    // NaN and infinity are rejected on every real number, including lists.
    for (const std::string& flag :
         {"--diff-freq", "--gwas-thresh", "--gsmr-ld-fdr", "--clump-kb", "--clump-r2"}) {
        for (const std::string& value : {"nan", "inf", "-inf"}) {
            expect_error(flag + " " + value, extend(gsmr_arguments(), {flag, value}));
        }
    }
    for (const std::string& value : {"nan", "inf", "-inf"}) {
        expect_error("heidi " + value, extend(gsmr_arguments(), {"--heidi-thresh", value}));
        expect_error("heidi global " + value,
                     extend(gsmr_arguments(), {"--heidi-thresh", "0.1", value}));
    }
    expect_error("maf nan", extend(gsmr_arguments(), {"--maf", "nan"}));
    expect_error("maf inf", extend(gsmr_arguments(), {"--maf", "inf"}));
    expect_error("max-maf nan", extend(gsmr_arguments(), {"--max-maf", "nan"}));
    expect_error("max-maf inf", extend(gsmr_arguments(), {"--max-maf", "inf"}));

    // The legacy triggers are command aliases, not options.
    expect_error("legacy gsmr trigger", extend(gsmr_arguments(), {"--gsmr-file", exposure, outcome}));
    expect_error("legacy mtcojo trigger", extend(mtcojo_arguments(), {"--mtcojo-file", traits}));
    expect_error("legacy direction spelling", extend(gsmr_arguments(), {"--gsmr-direction", "2"}));
    expect_error("legacy sample overlap spelling", extend(gsmr_arguments(), {"--gsmr-so", "0"}));
    expect_error("legacy snp alias", extend(gsmr_arguments(), {"--gsmr-snp", "5"}));
    expect_error("legacy bxy spelling", extend(mtcojo_arguments(), {"--mtcojo-bxy", bxy}));
    // The discontinued legacy spellings.
    expect_error("obsolete gsmr-alg", extend(gsmr_arguments(), {"--gsmr-alg", "0"}));
    expect_error("obsolete heidi-snp", extend(gsmr_arguments(), {"--heidi-snp", "5"}));
    expect_error("obsolete clump-p1", extend(gsmr_arguments(), {"--clump-p1", "1e-5"}));

    // The command-exclusive options of the other command are not offered.
    expect_error("gsmr bxy option", extend(gsmr_arguments(), {"--bxy-file", bxy}));
    expect_error("mtcojo direction noop", extend(mtcojo_arguments(), {"--direction", "1"}));
    expect_error("mtcojo sample overlap noop", extend(mtcojo_arguments(), {"--sample-overlap", "1"}));
    expect_error("mtcojo effect plot noop", extend(mtcojo_arguments(), {"--effect-plot"}));
    expect_error("mtcojo gsmr direction spelling",
                 extend(mtcojo_arguments(), {"--gsmr-direction", "1"}));

    // The disabled shared surface: options the workflows never read.
    expect_error("pheno rejected", extend(gsmr_arguments(), {"--pheno", "pheno.txt"}));
    expect_error("mpheno rejected", extend(gsmr_arguments(), {"--mpheno", "2"}));
    expect_error("qcovar rejected", extend(gsmr_arguments(), {"--qcovar", "q.txt"}));
    expect_error("covar rejected", extend(gsmr_arguments(), {"--covar", "c.txt"}));
    expect_error("update-sex rejected", extend(gsmr_arguments(), {"--update-sex", "sex.txt"}));
    expect_error("gxe rejected", extend(gsmr_arguments(), {"--gxe", "g.txt"}));

    // Command word and unknown options.
    expect_error("unknown command word", extend({"mr", exposure, outcome}, {"--bfile", "data", "--out", "out"}));
    expect_error("unknown option", extend(gsmr_arguments(), {"--nope"}));
    expect_error("mtcojo unknown option", extend(mtcojo_arguments(), {"--nope"}));
}

void check_help() {
    const cli::MrParseResult root = parse({"gsmr", "--help"});
    check(!root.should_run_ && root.exit_code_ == 0, "gsmr help: exit code 0 expected");
    check(!root.help_text_.empty(), "gsmr help: help text expected");
    check(root.help_text_.find("exposure-list") != std::string::npos, "gsmr help: lists exposure-list");
    check(root.help_text_.find("outcome-list") != std::string::npos, "gsmr help: lists outcome-list");
    for (const std::string& flag :
         {"--bfile", "--mbfile", "--keep", "--remove", "--extract", "--exclude", "--chr",
          "--autosome", "--maf", "--max-maf", "--update-ref-allele", "--update-freq", "--out",
          "--threads", "--ref-ld-chr", "--w-ld-chr", "--diff-freq", "--gwas-thresh", "--heidi-thresh",
          "--gsmr-ld-fdr", "--clump-kb", "--clump-r2", "--snp-min", "--gsmr2-beta", "--direction",
          "--sample-overlap", "--effect-plot"}) {
        check(root.help_text_.find(flag) != std::string::npos, "gsmr help: lists " + flag);
    }
    for (const std::string& flag :
         {"--gsmr-file", "--gsmr-direction", "--gsmr-so", "--gsmr-snp ", "--gsmr-snp-min",
          "--gsmr-alg", "--heidi-snp", "--clump-p1", "--mtcojo-bxy", "--bxy-file", "--pheno",
          "--mpheno", "--qcovar", "--covar", "--update-sex", "--gxe"}) {
        check(root.help_text_.find(flag) == std::string::npos, "gsmr help: no " + flag);
    }

    const cli::MrParseResult short_flag = parse({"gsmr", "-h"});
    check(!short_flag.should_run_ && short_flag.exit_code_ == 0, "gsmr -h: exit code 0 expected");

    // Help short-circuits the required positionals, --out and the LD pair.
    const cli::MrParseResult bare = parse({"mtcojo", "--help"});
    check(!bare.should_run_ && bare.exit_code_ == 0, "bare mtcojo help: exit code 0 expected");
    check(bare.help_text_.find("trait-list") != std::string::npos, "mtcojo help: lists trait-list");
    check(bare.help_text_.find("--bxy-file") != std::string::npos, "mtcojo help: lists --bxy-file");
    for (const std::string& flag :
         {"--ref-ld-chr", "--w-ld-chr", "--diff-freq", "--gwas-thresh", "--heidi-thresh",
          "--gsmr-ld-fdr", "--clump-kb", "--clump-r2", "--snp-min", "--gsmr2-beta", "--out",
          "--threads", "--bfile"}) {
        check(bare.help_text_.find(flag) != std::string::npos, "mtcojo help: lists " + flag);
    }
    for (const std::string& flag :
         {"--direction", "--sample-overlap", "--effect-plot", "--mtcojo-file", "--mtcojo-bxy"}) {
        check(bare.help_text_.find(flag) == std::string::npos, "mtcojo help: no " + flag);
    }
    const cli::MrParseResult mtcojo_short = parse({"mtcojo", "-h"});
    check(!mtcojo_short.should_run_ && mtcojo_short.exit_code_ == 0, "mtcojo -h: exit code 0 expected");
}

} // namespace

int main() {
    directory = std::filesystem::path("mr_cli_test_files");
    std::filesystem::create_directories(directory);
    auto write = [](const std::string& name) {
        const std::filesystem::path path = directory / name;
        std::ofstream stream(path);
        stream << "fixture" << std::endl;
        return path.string();
    };
    exposure = write("exposure.txt");
    outcome = write("outcome.txt");
    traits = write("traits.txt");
    bxy = write("bxy.txt");
    filter = write("filter.txt");
    missing = write("absent.txt");
    std::filesystem::remove(missing);
    ref_ld = (directory / "reference_ld").string();
    w_ld = (directory / "weights_ld").string();
    std::filesystem::create_directory(ref_ld);
    std::filesystem::create_directory(w_ld);

    check_defaults();
    check_explicit();
    check_usage_errors();
    check_help();
    std::filesystem::remove_all(directory);

    if (failures != 0) {
        std::cerr << failures << " MR CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "MR CLI parser checks passed" << std::endl;
    return 0;
}
