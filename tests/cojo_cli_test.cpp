// Parser unit tests for the migration-period `next cojo` command tree. The
// tests only exercise cli::parse_cojo_command: every usage error must come
// back as exit code 2 without touching the logger, and help must come back as
// exit code 0, both before any data file is read.

#include "cli/CojoCli.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

int failures = 0;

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

cli::CojoParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_cojo_command(static_cast<int>(argv.size()), argv.data());
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments);

// The ExistingFile validators need real files; they live in a directory under
// the ctest working directory (unique per build) and are removed when the
// guard goes out of scope.
struct TempFiles {
    std::filesystem::path directory_;
    std::filesystem::path summary_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;
    std::filesystem::path extract_;
    std::filesystem::path exclude_;
    std::filesystem::path ref_allele_;
    std::filesystem::path freq_;
    std::filesystem::path snplist_;

    TempFiles() : directory_(std::filesystem::path("cojo_cli_test_files")) {
        std::filesystem::create_directories(directory_);
        summary_ = write("summary.ma", "SNP A1 A2 freq b se p N\nrs1 A G 0.3 0.1 0.01 1e-6 500\n");
        keep_ = write("keep.txt", "fam1 ind1\n");
        remove_ = write("remove.txt", "fam1 ind2\n");
        extract_ = write("extract.txt", "rs1\n");
        exclude_ = write("exclude.txt", "rs2\n");
        ref_allele_ = write("ref.txt", "rs1 A G 0.3\n");
        freq_ = write("freq.txt", "rs1 0.3\n");
        snplist_ = write("given.txt", "rs1\n");
    }

    ~TempFiles() {
        std::error_code ignored;
        std::filesystem::remove_all(directory_, ignored);
    }

    std::filesystem::path write(const std::string& name, const std::string& content) {
        const std::filesystem::path path = directory_ / name;
        std::ofstream stream(path);
        stream << content;
        return path;
    }
};

std::string path_text(const std::filesystem::path& path) {
    return path.string();
}

std::vector<std::string> base_arguments(const std::filesystem::path& summary) {
    return {"cojo", "select", "--bfile", "data", "--summary-file", path_text(summary),
            "--out", "out"};
}

void check_select_defaults(const TempFiles& files) {
    const cli::CojoParseResult result = parse(base_arguments(files.summary_));
    if (!check(result.should_run_, "select defaults: parse unexpectedly failed: " + result.error_message_)) return;
    const cli::CojoCommand& command = result.command_;
    check(command.action_ == cli::CojoAction::Select, "select defaults: wrong action");
    check(command.selection_algorithm_ == 0, "select defaults: method should be stepwise (0)");
    check(command.top_snps_ == -1, "select defaults: top_snps should be unset");
    check(command.p_cutoff_ == 5e-8, "select defaults: p_cutoff should be 5e-8");
    check(command.collinearity_ == 0.9, "select defaults: collinearity should be 0.9");
    check(command.window_kb_ == 10000, "select defaults: window should be 10000 kb");
    check(command.conditional_output_threshold_ == -1.0,
          "select defaults: conditional output threshold should be unset");
    check(!command.genomic_control_, "select defaults: genomic control should be off");
    check(command.genomic_control_value_ == -1.0, "select defaults: gc value should be unset");
    check(command.runtime_.threads_ == 0, "select defaults: threads should follow the environment");
    check(command.input_.bfile_ == "data", "select defaults: bfile");
    check(command.input_.mbfile_.empty(), "select defaults: mbfile should be empty");
    check(command.runtime_.out_ == "out", "select defaults: out");
    check(command.summary_file_ == path_text(files.summary_), "select defaults: summary file");
    check(command.input_.maf_ == 0.0 && command.input_.max_maf_ == 0.0,
          "select defaults: maf filters unset");
    check(command.input_.chr_ == 0 && !command.input_.autosome_,
          "select defaults: chromosome unset");
    check(command.frequency_threshold_ == 0.2, "select defaults: diff-freq should be 0.2");
}

void check_select_explicit_mapping(const TempFiles& files) {
    const std::vector<std::string> arguments = {
        "cojo", "select", "--mbfile", "files.list", "--summary-file", path_text(files.summary_),
        "--out", "out", "--method", "backward", "--p-cutoff", "0.5", "--collinearity", "0.5",
        "--window-kb", "5000", "--genomic-control", "2.5", "--keep", path_text(files.keep_),
        "--remove", path_text(files.remove_), "--extract", path_text(files.extract_),
        "--exclude", path_text(files.exclude_), "--chr", "5", "--autosome", "--maf", "0.05",
        "--max-maf", "0.4", "--update-ref-allele", path_text(files.ref_allele_),
        "--update-freq", path_text(files.freq_), "--threads", "8"};
    const cli::CojoParseResult result = parse(arguments);
    if (!check(result.should_run_, "select explicit: parse unexpectedly failed: " + result.error_message_)) return;
    const cli::CojoCommand& command = result.command_;
    check(command.selection_algorithm_ == 2, "select explicit: backward maps to algorithm 2");
    check(command.p_cutoff_ == 0.5, "select explicit: p cutoff");
    check(command.collinearity_ == 0.5, "select explicit: collinearity");
    check(command.window_kb_ == 5000, "select explicit: window kb");
    check(command.genomic_control_ && command.genomic_control_value_ == 2.5,
          "select explicit: genomic control value");
    check(command.input_.keep_file_ == path_text(files.keep_), "select explicit: keep");
    check(command.input_.remove_file_ == path_text(files.remove_), "select explicit: remove");
    check(command.input_.extract_file_ == path_text(files.extract_), "select explicit: extract");
    check(command.input_.exclude_file_ == path_text(files.exclude_), "select explicit: exclude");
    check(command.input_.chr_ == 5, "select explicit: chr");
    check(command.input_.autosome_, "select explicit: autosome");
    check(command.input_.maf_ == 0.05, "select explicit: maf");
    check(command.input_.max_maf_ == 0.4, "select explicit: max maf");
    check(command.input_.update_ref_allele_file_ == path_text(files.ref_allele_),
          "select explicit: update-ref-allele");
    check(command.input_.update_freq_file_ == path_text(files.freq_),
          "select explicit: update-freq");
    check(command.runtime_.threads_ == 8, "select explicit: threads");
    check(command.input_.mbfile_ == "files.list", "select explicit: mbfile");
}

void check_method_and_flag_mapping(const TempFiles& files) {
    auto base = [&files](const std::string& extra_method) {
        return std::vector<std::string>{"cojo", "select", "--bfile", "data",
                                        "--summary-file", path_text(files.summary_), "--out", "out",
                                        "--method", extra_method};
    };
    const cli::CojoParseResult stepwise = parse(base("stepwise"));
    check(stepwise.should_run_ && stepwise.command_.selection_algorithm_ == 0,
          "method stepwise maps to algorithm 0");
    const cli::CojoParseResult forward = parse(base("forward"));
    check(forward.should_run_ && forward.command_.selection_algorithm_ == 1,
          "method forward maps to algorithm 1");

    const std::vector<std::string> top = {
        "cojo", "select", "--bfile", "data", "--summary-file", path_text(files.summary_),
        "--out", "out", "--top-snps", "7"};
    const cli::CojoParseResult top_result = parse(top);
    check(top_result.should_run_ && top_result.command_.top_snps_ == 7,
          "top-snps maps to top_snps and keeps the default p cutoff");
    check(top_result.command_.p_cutoff_ == 5e-8,
          "top-snps leaves p_cutoff at the default; the workflow forces 0.5");

    const std::vector<std::string> conditional_p = {
        "cojo", "select", "--bfile", "data", "--summary-file", path_text(files.summary_),
        "--out", "out", "--conditional-output-p", "0.001"};
    const cli::CojoParseResult conditional_result = parse(conditional_p);
    check(conditional_result.should_run_ &&
              conditional_result.command_.conditional_output_threshold_ == 0.001,
          "conditional-output-p maps to the typed threshold");
}

void check_other_actions(const TempFiles& files) {
    const std::vector<std::string> joint = {"cojo", "joint", "--bfile", "data",
                                            "--summary-file", path_text(files.summary_), "--out", "out"};
    const cli::CojoParseResult joint_result = parse(joint);
    check(joint_result.should_run_, "joint: parse failed: " + joint_result.error_message_);
    check(joint_result.command_.action_ == cli::CojoAction::Joint, "joint: wrong action");
    check(joint_result.command_.window_kb_ == 10000 && joint_result.command_.collinearity_ == 0.9,
          "joint: defaults match the spec");

    const std::vector<std::string> cond = {"cojo", "cond", path_text(files.snplist_),
                                           "--bfile", "data", "--summary-file", path_text(files.summary_),
                                           "--out", "out", "--conditional-output-p", "0"};
    const cli::CojoParseResult cond_result = parse(cond);
    check(cond_result.should_run_, "cond: parse failed: " + cond_result.error_message_);
    check(cond_result.command_.action_ == cli::CojoAction::Cond, "cond: wrong action");
    check(cond_result.command_.given_snplist_file_ == path_text(files.snplist_),
          "cond: positional snplist");
    check(cond_result.command_.conditional_output_threshold_ == 0.0,
          "cond: explicit zero threshold is accepted");

    const std::vector<std::string> sblup = {"cojo", "sblup", "0.05", "--bfile", "data",
                                            "--summary-file", path_text(files.summary_), "--out", "out",
                                            "--window-kb", "20000"};
    const cli::CojoParseResult sblup_result = parse(sblup);
    check(sblup_result.should_run_, "sblup: parse failed: " + sblup_result.error_message_);
    check(sblup_result.command_.action_ == cli::CojoAction::Sblup, "sblup: wrong action");
    check(sblup_result.command_.sblup_lambda_ == 0.05, "sblup: positional lambda");
    check(sblup_result.command_.window_kb_ == 20000, "sblup: window kb");
    check(!sblup_result.command_.genomic_control_, "sblup: no genomic control");
    check(sblup_result.command_.selection_algorithm_ == 0, "sblup: algorithm default");

    // --diff-freq reaches the summary-statistics check of every action; the
    // bounds are inclusive (0 drops every SNP whose frequency differs at all)
    // and 1 is the loosest bound, though it still drops a 0-versus-1
    // difference.
    const std::vector<std::vector<std::string>> bases = {
        {"cojo", "select", "--bfile", "data", "--summary-file", path_text(files.summary_), "--out", "out"},
        {"cojo", "joint", "--bfile", "data", "--summary-file", path_text(files.summary_), "--out", "out"},
        {"cojo", "cond", path_text(files.snplist_), "--bfile", "data", "--summary-file",
         path_text(files.summary_), "--out", "out"},
        {"cojo", "sblup", "0.05", "--bfile", "data", "--summary-file", path_text(files.summary_),
         "--out", "out"},
    };
    for (const std::vector<std::string>& base : bases) {
        const std::string& action = base[1];
        std::vector<std::string> at_one_arguments = base;
        at_one_arguments.push_back("--diff-freq");
        at_one_arguments.push_back("1");
        const cli::CojoParseResult at_one = parse(at_one_arguments);
        check(at_one.should_run_ && at_one.command_.frequency_threshold_ == 1.0,
              action + ": --diff-freq 1 maps to the typed threshold: " + at_one.error_message_);
        std::vector<std::string> strict_arguments = base;
        strict_arguments.push_back("--diff-freq");
        strict_arguments.push_back("0");
        const cli::CojoParseResult strict = parse(strict_arguments);
        check(strict.should_run_ && strict.command_.frequency_threshold_ == 0.0,
              action + ": --diff-freq 0 maps to the typed threshold: " + strict.error_message_);
        const cli::CojoParseResult unset = parse(base);
        check(unset.should_run_ && unset.command_.frequency_threshold_ == 0.2,
              action + ": diff-freq defaults to 0.2: " + unset.error_message_);
    }
}

void check_genomic_control_forms(const TempFiles& files) {
    const std::string summary = path_text(files.summary_);

    const cli::CojoParseResult auto_spelling = parse({"cojo", "joint", "--bfile", "data",
                                                      "--summary-file", summary, "--out", "out",
                                                      "--genomic-control", "auto"});
    check(auto_spelling.should_run_ && auto_spelling.command_.genomic_control_ &&
              auto_spelling.command_.genomic_control_value_ == -1.0,
          "genomic control: auto spelling");
    const cli::CojoParseResult boundary = parse({"cojo", "joint", "--bfile", "data",
                                                 "--summary-file", summary, "--out", "out",
                                                 "--genomic-control", "10"});
    check(boundary.should_run_ && boundary.command_.genomic_control_value_ == 10.0,
          "genomic control: boundary value 10 accepted");
    const cli::CojoParseResult value_one = parse({"cojo", "cond", path_text(files.snplist_),
                                                  "--bfile", "data", "--summary-file", summary,
                                                  "--out", "out", "--genomic-control", "1"});
    check(value_one.should_run_ && value_one.command_.genomic_control_value_ == 1.0,
          "genomic control: boundary value 1 accepted");

    // The new spec takes exactly one value; the legacy bare flag spelling is
    // not carried over.
    expect_usage_error("genomic control bare flag",
                       {"cojo", "joint", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--genomic-control"});
    expect_usage_error("genomic control bare flag before another option",
                       {"cojo", "joint", "--bfile", "data", "--summary-file", summary,
                        "--genomic-control", "--out", "out"});
}

void check_non_finite_rejections(const TempFiles& files) {
    const std::string summary = path_text(files.summary_);
    expect_usage_error("p cutoff nan",
                       {"cojo", "select", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--p-cutoff", "nan"});
    expect_usage_error("p cutoff inf",
                       {"cojo", "select", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--p-cutoff", "inf"});
    expect_usage_error("sblup lambda nan",
                       {"cojo", "sblup", "nan", "--bfile", "data", "--summary-file", summary, "--out", "out"});
    expect_usage_error("sblup lambda inf",
                       {"cojo", "sblup", "inf", "--bfile", "data", "--summary-file", summary, "--out", "out"});
    expect_usage_error("max maf inf",
                       {"cojo", "select", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--max-maf", "inf"});
    expect_usage_error("max maf nan",
                       {"cojo", "select", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--max-maf", "nan"});
    expect_usage_error("maf nan",
                       {"cojo", "select", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--maf", "nan"});
    expect_usage_error("collinearity nan",
                       {"cojo", "joint", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--collinearity", "nan"});
    expect_usage_error("collinearity inf",
                       {"cojo", "select", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--collinearity", "inf"});
    expect_usage_error("conditional output nan",
                       {"cojo", "select", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--conditional-output-p", "nan"});
    expect_usage_error("conditional output nan on cond",
                       {"cojo", "cond", path_text(files.snplist_), "--bfile", "data", "--summary-file",
                        summary, "--out", "out", "--conditional-output-p", "nan"});
    expect_usage_error("genomic control nan",
                       {"cojo", "joint", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--genomic-control", "nan"});
    expect_usage_error("genomic control inf",
                       {"cojo", "joint", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--genomic-control", "inf"});
    expect_usage_error("genomic control trailing junk",
                       {"cojo", "joint", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--genomic-control", "2.0junk"});

    expect_usage_error("diff freq nan",
                       {"cojo", "joint", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--diff-freq", "nan"});
    expect_usage_error("diff freq inf",
                       {"cojo", "sblup", "0.05", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--diff-freq", "inf"});

    // The unset conditional output threshold (-1) must never trip the finite
    // check; it is only validated when the option is actually given.
    const cli::CojoParseResult unset_conditional =
        parse({"cojo", "cond", path_text(files.snplist_), "--bfile", "data", "--summary-file", summary,
               "--out", "out"});
    check(unset_conditional.should_run_,
          "unset conditional threshold must parse: " + unset_conditional.error_message_);
    check(unset_conditional.command_.conditional_output_threshold_ == -1.0,
          "unset conditional threshold stays -1");
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::CojoParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& first_extra,
                                const std::vector<std::string>& second_extra) {
    arguments.insert(arguments.end(), first_extra.begin(), first_extra.end());
    arguments.insert(arguments.end(), second_extra.begin(), second_extra.end());
    return arguments;
}

void check_region_filters(const TempFiles& files) {
    const std::string summary = path_text(files.summary_);
    const std::vector<std::string> select_base = {"cojo", "select", "--bfile", "data",
                                                  "--summary-file", summary, "--out", "out"};
    const cli::CojoParseResult plain = parse(select_base);
    if (check(plain.should_run_, "region defaults: parse failed: " + plain.error_message_)) {
        const cli::RegionFilterOptions& region = plain.command_.region_;
        check(region.extract_snp_.empty() && region.exclude_snp_.empty() &&
                  region.extract_region_snp_.empty() && region.exclude_region_snp_.empty(),
              "region defaults: SNP names unset");
        check(region.extract_region_snp_kb_ == 0 && region.exclude_region_snp_kb_ == 0 &&
                  region.extract_region_chr_ == 0 && region.extract_region_bp_ == 0 &&
                  region.extract_region_kb_ == 0 && region.exclude_region_chr_ == 0 &&
                  region.exclude_region_bp_ == 0 && region.exclude_region_kb_ == 0,
              "region defaults: windows unset");
    }

    // Every action shares the six legacy filters; the windows stay in kb and
    // the shared loader converts them.
    const std::vector<std::string> filters = {"--exclude-snp", "rs5", "--extract-region-snp", "rs9",
                                              "50", "--exclude-region-bp", "2", "2000", "50"};
    const std::vector<std::vector<std::string>> bases = {
        select_base,
        {"cojo", "joint", "--bfile", "data", "--summary-file", summary, "--out", "out"},
        {"cojo", "cond", path_text(files.snplist_), "--bfile", "data", "--summary-file", summary, "--out", "out"},
        {"cojo", "sblup", "0.05", "--bfile", "data", "--summary-file", summary, "--out", "out"},
    };
    for (const std::vector<std::string>& base : bases) {
        const cli::CojoParseResult result = parse(extend(base, filters));
        if (!check(result.should_run_, base[1] + ": region filters must parse: " + result.error_message_)) continue;
        const cli::RegionFilterOptions& region = result.command_.region_;
        check(region.exclude_snp_ == "rs5", base[1] + ": exclude-snp");
        check(region.extract_region_snp_ == "rs9" && region.extract_region_snp_kb_ == 50,
              base[1] + ": extract-region-snp name and window");
        check(region.exclude_region_chr_ == 2 && region.exclude_region_bp_ == 2000 && region.exclude_region_kb_ == 50,
              base[1] + ": exclude-region-bp fields");
    }

    // A single-SNP spelling and its region alternative are mutually exclusive,
    // the windows are integers in [1, 100000] kb on one shared value, and the
    // bp chromosome is in [1, 100].
    expect_usage_error("extract snp with extract region snp",
                       extend(select_base, {"--extract-snp", "rs1", "--extract-region-snp", "rs2", "50"}));
    expect_usage_error("exclude snp with exclude region snp",
                       extend(select_base, {"--exclude-snp", "rs1", "--exclude-region-snp", "rs2", "50"}));
    expect_usage_error("region window zero", extend(select_base, {"--extract-region-bp", "1", "2000", "0"}));
    expect_usage_error("region window above ceiling",
                       extend(select_base, {"--exclude-region-bp", "1", "2000", "100001"}));
    expect_usage_error("region window not an integer",
                       extend(select_base, {"--extract-region-snp", "rs1", "x"}));
    expect_usage_error("region chromosome zero", extend(select_base, {"--extract-region-bp", "0", "2000", "50"}));
    expect_usage_error("region chromosome above ceiling",
                       extend(select_base, {"--exclude-region-bp", "101", "2000", "50"}));
    expect_usage_error("region windows differ",
                       extend(select_base, {"--extract-region-snp", "rs1", "50", "--exclude-region-bp", "1", "2000", "60"}));
    expect_usage_error("sblup region windows differ",
                       {"cojo", "sblup", "0.05", "--bfile", "data", "--summary-file", summary, "--out", "out",
                        "--extract-region-bp", "1", "2000", "50", "--exclude-region-bp", "1", "2000", "60"});
}

void check_usage_errors(const TempFiles& files) {
    const std::string summary = path_text(files.summary_);
    const std::vector<std::string> select_base = {"cojo", "select", "--bfile", "data",
                                                  "--summary-file", summary};
    const std::vector<std::string> joint_base = {"cojo", "joint", "--bfile", "data",
                                                 "--summary-file", summary};
    const std::vector<std::string> cond_base = {"cojo", "cond", path_text(files.snplist_),
                                                "--bfile", "data", "--summary-file", summary};
    const std::vector<std::string> sblup_base = {"cojo", "sblup", "0.05", "--bfile", "data",
                                                 "--summary-file", summary};
    const std::vector<std::string> out = {"--out", "out"};

    expect_usage_error("missing summary", {"cojo", "select", "--bfile", "data", "--out", "out"});
    expect_usage_error("missing out", {"cojo", "select", "--bfile", "data", "--summary-file", summary});
    expect_usage_error("both inputs", extend(select_base, {"--mbfile", "list", "--out", "out"}));
    expect_usage_error("no input", {"cojo", "select", "--summary-file", summary, "--out", "out"});
    expect_usage_error("no action", {"cojo", "--summary-file", summary, "--out", "out"});
    expect_usage_error("unknown action", {"cojo", "merge", "--summary-file", summary});
    // require_subcommand(1) rejects zero and multiple actions at the CLI11
    // layer; a second action word is an unexpected positional everywhere.
    expect_usage_error("multiple actions",
                       {"cojo", "select", "joint", "--bfile", "data", "--summary-file", summary,
                        "--out", "out"});
    expect_usage_error("multiple actions with lambda",
                       {"cojo", "sblup", "0.05", "cond", "--bfile", "data", "--summary-file", summary,
                        "--out", "out"});
    expect_usage_error("top and p", extend(select_base, out, {"--top-snps", "2", "--p-cutoff", "0.002"}));
    expect_usage_error("backward top",
                       extend(select_base, out, {"--method", "backward", "--top-snps", "3"}));
    expect_usage_error("backward conditional output",
                       extend(select_base, out, {"--method", "backward", "--conditional-output-p", "0.01"}));
    expect_usage_error("p above stepwise ceiling", extend(select_base, out, {"--p-cutoff", "0.06"}));
    expect_usage_error("p zero", extend(select_base, out, {"--p-cutoff", "0"}));
    expect_usage_error("backward p zero",
                       extend(select_base, out, {"--method", "backward", "--p-cutoff", "0"}));
    expect_usage_error("backward p above one",
                       extend(select_base, out, {"--method", "backward", "--p-cutoff", "1.1"}));
    expect_usage_error("genomic control below range",
                       extend(select_base, out, {"--genomic-control", "0.5"}));
    expect_usage_error("genomic control above range",
                       extend(select_base, out, {"--genomic-control", "10.5"}));
    expect_usage_error("genomic control not a number",
                       extend(select_base, out, {"--genomic-control", "abc"}));
    expect_usage_error("max maf zero", extend(select_base, out, {"--max-maf", "0"}));
    expect_usage_error("max maf above half", extend(select_base, out, {"--max-maf", "0.6"}));
    expect_usage_error("maf above max maf",
                       extend(select_base, out, {"--maf", "0.4", "--max-maf", "0.2"}));
    expect_usage_error("maf above half", extend(select_base, out, {"--maf", "0.6"}));
    expect_usage_error("window below floor", extend(select_base, out, {"--window-kb", "50"}));
    expect_usage_error("window above ceiling", extend(select_base, out, {"--window-kb", "100001"}));
    expect_usage_error("top snps above ceiling", extend(select_base, out, {"--top-snps", "10001"}));
    expect_usage_error("chr above ceiling", extend(select_base, out, {"--chr", "101"}));
    expect_usage_error("threads zero", extend(select_base, out, {"--threads", "0"}));
    expect_usage_error("threads above ceiling", extend(select_base, out, {"--threads", "1001"}));
    expect_usage_error("method unknown", extend(select_base, out, {"--method", "random"}));
    expect_usage_error("diff freq negative", extend(select_base, out, {"--diff-freq", "-0.1"}));
    expect_usage_error("diff freq above one", extend(select_base, out, {"--diff-freq", "1.5"}));
    expect_usage_error("diff freq not a number", extend(select_base, out, {"--diff-freq", "abc"}));
    expect_usage_error("legacy flag rejected", extend(select_base, out, {"--cojo-slct"}));
    expect_usage_error("select positional", extend(select_base, out, {"junk"}));
    expect_usage_error("joint selection option", extend(joint_base, out, {"--p-cutoff", "0.001"}));
    expect_usage_error("joint top snps", extend(joint_base, out, {"--top-snps", "3"}));
    expect_usage_error("joint conditional output",
                       extend(joint_base, out, {"--conditional-output-p", "0.01"}));
    expect_usage_error("cond selection method", extend(cond_base, out, {"--method", "forward"}));
    expect_usage_error("cond without snplist",
                       {"cojo", "cond", "--bfile", "data", "--summary-file", summary, "--out", "out"});
    expect_usage_error("sblup negative lambda",
                       {"cojo", "sblup", "-0.5", "--bfile", "data", "--summary-file", summary,
                        "--out", "out"});
    expect_usage_error("sblup without lambda",
                       {"cojo", "sblup", "--bfile", "data", "--summary-file", summary, "--out", "out"});
    expect_usage_error("sblup genomic control", extend(sblup_base, out, {"--genomic-control", "2"}));
    expect_usage_error("sblup collinearity", extend(sblup_base, out, {"--collinearity", "0.5"}));
    expect_usage_error("sblup conditional output",
                       extend(sblup_base, out, {"--conditional-output-p", "0.01"}));
    expect_usage_error("missing summary file on disk",
                       {"cojo", "select", "--bfile", "data", "--summary-file", "does_not_exist.ma",
                        "--out", "out"});

    // Backward accepts the wide p range so it can carry the legacy
    // top-SNPs+backward p=0.5 behavior; the boundary values are valid.
    const cli::CojoParseResult backward_wide =
        parse(extend(select_base, out, {"--method", "backward", "--p-cutoff", "0.5"}));
    check(backward_wide.should_run_, "backward p 0.5 must be accepted: " + backward_wide.error_message_);
    const cli::CojoParseResult backward_boundary =
        parse(extend(select_base, out, {"--method", "backward", "--p-cutoff", "1"}));
    check(backward_boundary.should_run_,
          "backward p 1 must be accepted: " + backward_boundary.error_message_);
    const cli::CojoParseResult stepwise_ceiling = parse(extend(select_base, out, {"--p-cutoff", "0.05"}));
    check(stepwise_ceiling.should_run_,
          "stepwise p 0.05 must be accepted: " + stepwise_ceiling.error_message_);
}

void check_help() {
    const cli::CojoParseResult root = parse({"cojo", "--help"});
    check(!root.should_run_ && root.exit_code_ == 0, "root help: exit code 0 expected");
    check(!root.help_text_.empty(), "root help: help text expected");
    check(root.help_text_.find("select") != std::string::npos, "root help: mentions the actions");

    const cli::CojoParseResult select = parse({"cojo", "select", "--help"});
    check(!select.should_run_ && select.exit_code_ == 0, "select help: exit code 0 expected");
    check(select.help_text_.find("--p-cutoff") != std::string::npos, "select help: lists --p-cutoff");
    check(select.help_text_.find("--summary-file") != std::string::npos, "select help: lists --summary-file");
    check(select.help_text_.find("--diff-freq") != std::string::npos, "select help: lists --diff-freq");

    const cli::CojoParseResult short_flag = parse({"cojo", "joint", "-h"});
    check(!short_flag.should_run_ && short_flag.exit_code_ == 0, "joint -h: exit code 0 expected");

    // Help short-circuits the required options and the input rule.
    const cli::CojoParseResult bare_select = parse({"cojo", "sblup", "--help"});
    check(!bare_select.should_run_ && bare_select.exit_code_ == 0, "sblup help: exit code 0 expected");
}

} // namespace

int main() {
    TempFiles files;
    check_select_defaults(files);
    check_select_explicit_mapping(files);
    check_method_and_flag_mapping(files);
    check_other_actions(files);
    check_region_filters(files);
    check_genomic_control_forms(files);
    check_non_finite_rejections(files);
    check_usage_errors(files);
    check_help();

    if (failures != 0) {
        std::cerr << failures << " cojo CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "cojo CLI parser checks passed" << std::endl;
    return 0;
}
