// Parser unit tests for the migration-period `next grm` command tree. The
// tests only exercise cli::parse_grm_command: every usage error must come
// back as exit code 2 without touching the logger, and help must come back as
// exit code 0, both before any data file is read.

#include "cli/GrmCli.h"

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

cli::GrmParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_grm_command(static_cast<int>(argv.size()), argv.data());
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments);

// The ExistingFile validators need real files; they live in a directory under
// the ctest working directory (unique per build) and are removed when the
// guard goes out of scope.
struct TempFiles {
    std::filesystem::path directory_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;
    std::filesystem::path extract_;
    std::filesystem::path exclude_;
    std::filesystem::path ref_allele_;
    std::filesystem::path freq_;
    std::filesystem::path sex_;
    std::filesystem::path subpopulation_;

    TempFiles() : directory_(std::filesystem::path("grm_cli_test_files")) {
        std::filesystem::create_directories(directory_);
        keep_ = write("keep.txt", "fam1 ind1\n");
        remove_ = write("remove.txt", "fam1 ind2\n");
        extract_ = write("extract.txt", "rs1\n");
        exclude_ = write("exclude.txt", "rs2\n");
        ref_allele_ = write("ref.txt", "rs1 A G 0.3\n");
        freq_ = write("freq.txt", "rs1 0.3\n");
        sex_ = write("sex.txt", "fam1 ind1 1\n");
        subpopulation_ = write("groups.txt", "fam1 ind1 A\nfam1 ind2 B\n");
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

std::vector<std::string> base_arguments() {
    return {"grm", "build", "--bfile", "data", "--out", "out"};
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::GrmParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

void check_build_defaults() {
    const cli::GrmParseResult result = parse(base_arguments());
    if (!check(result.should_run_, "build defaults: parse unexpectedly failed: " + result.error_message_)) return;
    const cli::GrmCommand& command = result.command_;
    check(command.action_ == cli::GrmAction::Build, "build defaults: wrong action");
    check(command.algorithm_ == 0, "build defaults: algorithm should be 0 (VanRaden)");
    check(!command.dominance_, "build defaults: dominance should be off");
    check(!command.xchr_, "build defaults: xchr should be off");
    check(!command.inbred_, "build defaults: inbred should be off");
    check(!command.diagonal_f3_, "build defaults: f3 diagonal should be off");
    check(command.output_binary_, "build defaults: output should be binary");
    check(command.subpopulation_file_.empty(), "build defaults: subpopulation should be unset");
    check(command.rm_high_ld_ == -1.0, "build defaults: rm-high-ld should be unset (-1)");
    check(command.runtime_.threads_ == 0, "build defaults: threads should follow the environment");
    check(command.input_.bfile_ == "data", "build defaults: bfile");
    check(command.input_.mbfile_.empty(), "build defaults: mbfile should be empty");
    check(command.input_.update_sex_file_.empty(), "build defaults: update-sex should be unset");
    check(command.runtime_.out_ == "out", "build defaults: out");
    check(command.input_.maf_ == 0.0 && command.input_.max_maf_ == 0.0,
          "build defaults: maf filters unset");
    check(command.input_.chr_ == 0 && !command.input_.autosome_,
          "build defaults: chromosome unset");
}

void check_explicit_mapping(const TempFiles& files) {
    const std::vector<std::string> arguments = {
        "grm", "build", "--mbfile", "files.list", "--out", "out", "--algorithm", "1",
        "--dominance", "--inbred", "--output-format", "gz",
        "--subpopulation-file", path_text(files.subpopulation_), "--rm-high-ld", "0.8",
        "--keep", path_text(files.keep_), "--remove", path_text(files.remove_),
        "--extract", path_text(files.extract_), "--exclude", path_text(files.exclude_),
        "--chr", "5", "--autosome", "--maf", "0.05", "--max-maf", "0.4",
        "--update-ref-allele", path_text(files.ref_allele_), "--update-freq", path_text(files.freq_),
        "--threads", "8"};
    const cli::GrmParseResult result = parse(arguments);
    if (!check(result.should_run_, "build explicit: parse unexpectedly failed: " + result.error_message_)) return;
    const cli::GrmCommand& command = result.command_;
    check(command.algorithm_ == 1, "build explicit: algorithm");
    check(command.dominance_, "build explicit: dominance");
    check(command.inbred_, "build explicit: inbred");
    check(!command.output_binary_, "build explicit: gz output format");
    check(command.subpopulation_file_ == path_text(files.subpopulation_),
          "build explicit: subpopulation file");
    check(command.rm_high_ld_ == 0.8, "build explicit: rm-high-ld");
    check(command.input_.keep_file_ == path_text(files.keep_), "build explicit: keep");
    check(command.input_.remove_file_ == path_text(files.remove_), "build explicit: remove");
    check(command.input_.extract_file_ == path_text(files.extract_), "build explicit: extract");
    check(command.input_.exclude_file_ == path_text(files.exclude_), "build explicit: exclude");
    check(command.input_.chr_ == 5, "build explicit: chr");
    check(command.input_.autosome_, "build explicit: autosome");
    check(command.input_.maf_ == 0.05, "build explicit: maf");
    check(command.input_.max_maf_ == 0.4, "build explicit: max maf");
    check(command.input_.update_ref_allele_file_ == path_text(files.ref_allele_),
          "build explicit: update-ref-allele");
    check(command.input_.update_freq_file_ == path_text(files.freq_),
          "build explicit: update-freq");
    check(command.runtime_.threads_ == 8, "build explicit: threads");
    check(command.input_.mbfile_ == "files.list", "build explicit: mbfile");
}

void check_shared_flags(const TempFiles& files) {
    // Both legacy f3+gz orders are valid capabilities with explicit new
    // spellings: plain --f3-diagonal keeps the binary writer (the legacy
    // gz-then-f3 order) and --f3-diagonal --output-format gz selects the gzip
    // writer (the legacy f3-then-gz order).
    const cli::GrmParseResult f3 = parse(extend(base_arguments(), {"--f3-diagonal"}));
    check(f3.should_run_ && f3.command_.diagonal_f3_ && f3.command_.output_binary_,
          "f3 diagonal maps to the typed flag and keeps the binary default");

    const cli::GrmParseResult f3_gz =
        parse(extend(base_arguments(), {"--f3-diagonal", "--output-format", "gz"}));
    check(f3_gz.should_run_ && f3_gz.command_.diagonal_f3_ && !f3_gz.command_.output_binary_,
          "f3 diagonal with gz parses and keeps both typed settings");
    const cli::GrmParseResult gz_f3 =
        parse(extend(base_arguments(), {"--output-format", "gz", "--f3-diagonal"}));
    check(gz_f3.should_run_ && gz_f3.command_.diagonal_f3_ && !gz_f3.command_.output_binary_,
          "gz with f3 diagonal parses in the reverse order as well");

    const cli::GrmParseResult binary =
        parse(extend(base_arguments(), {"--output-format", "binary"}));
    check(binary.should_run_ && binary.command_.output_binary_,
          "explicit binary output format keeps output_binary_");

    const cli::GrmParseResult xchr = parse(extend(base_arguments(), {"--xchr"}));
    check(xchr.should_run_ && xchr.command_.xchr_, "xchr maps to the typed flag");

    const cli::GrmParseResult sex = parse(extend(base_arguments(), {"--update-sex", path_text(files.sex_)}));
    check(sex.should_run_ && sex.command_.input_.update_sex_file_ == path_text(files.sex_),
          "update-sex maps to the typed input slice");

    const cli::GrmParseResult rm_ld = parse(extend(base_arguments(), {"--rm-high-ld", "0.5"}));
    check(rm_ld.should_run_ && rm_ld.command_.rm_high_ld_ == 0.5,
          "rm-high-ld accepts the open interval bounds");
    const cli::GrmParseResult rm_ld_boundary_low =
        parse(extend(base_arguments(), {"--rm-high-ld", "0.0001"}));
    check(rm_ld_boundary_low.should_run_, "rm-high-ld just above zero is accepted");
    const cli::GrmParseResult rm_ld_boundary_high =
        parse(extend(base_arguments(), {"--rm-high-ld", "0.9999"}));
    check(rm_ld_boundary_high.should_run_, "rm-high-ld just below one is accepted");
}

void check_non_finite_rejections() {
    expect_usage_error("rm-high-ld nan", extend(base_arguments(), {"--rm-high-ld", "nan"}));
    expect_usage_error("rm-high-ld inf", extend(base_arguments(), {"--rm-high-ld", "inf"}));
    expect_usage_error("rm-high-ld zero", extend(base_arguments(), {"--rm-high-ld", "0"}));
    expect_usage_error("rm-high-ld one", extend(base_arguments(), {"--rm-high-ld", "1"}));
    expect_usage_error("rm-high-ld above range", extend(base_arguments(), {"--rm-high-ld", "1.5"}));
    expect_usage_error("rm-high-ld negative", extend(base_arguments(), {"--rm-high-ld", "-0.5"}));
    expect_usage_error("rm-high-ld trailing junk", extend(base_arguments(), {"--rm-high-ld", "0.5junk"}));
    expect_usage_error("maf nan", extend(base_arguments(), {"--maf", "nan"}));
    expect_usage_error("maf inf", extend(base_arguments(), {"--maf", "inf"}));
    expect_usage_error("max-maf nan", extend(base_arguments(), {"--max-maf", "nan"}));
    expect_usage_error("max-maf inf", extend(base_arguments(), {"--max-maf", "inf"}));
}

void check_usage_errors(const TempFiles& files) {
    expect_usage_error("missing out", {"grm", "build", "--bfile", "data"});
    expect_usage_error("both inputs", extend(base_arguments(), {"--mbfile", "list"}));
    expect_usage_error("no input", {"grm", "build", "--out", "out"});
    expect_usage_error("no action", {"grm", "--bfile", "data", "--out", "out"});
    expect_usage_error("unknown action", {"grm", "unknown", "--bfile", "data", "--out", "out"});
    // require_subcommand(1) rejects zero and multiple actions at the CLI11
    // layer; a second action word is an unexpected positional everywhere.
    expect_usage_error("multiple actions",
                       extend(base_arguments(), {"build", "--dominance"}));
    expect_usage_error("algorithm above range", extend(base_arguments(), {"--algorithm", "2"}));
    expect_usage_error("algorithm negative", extend(base_arguments(), {"--algorithm", "-1"}));
    expect_usage_error("algorithm not a number", extend(base_arguments(), {"--algorithm", "abc"}));
    expect_usage_error("output format unknown", extend(base_arguments(), {"--output-format", "text"}));
    expect_usage_error("xchr with dominance", extend(base_arguments(), {"--xchr", "--dominance"}));
    expect_usage_error("dominance with xchr", extend(base_arguments(), {"--dominance", "--xchr"}));
    expect_usage_error("maf above half", extend(base_arguments(), {"--maf", "0.6"}));
    expect_usage_error("max-maf zero", extend(base_arguments(), {"--max-maf", "0"}));
    expect_usage_error("chr above ceiling", extend(base_arguments(), {"--chr", "101"}));
    expect_usage_error("threads zero", extend(base_arguments(), {"--threads", "0"}));
    expect_usage_error("threads above ceiling", extend(base_arguments(), {"--threads", "1001"}));
    expect_usage_error("legacy flag rejected", extend(base_arguments(), {"--make-grm-v1"}));
    expect_usage_error("legacy trigger rejected", extend(base_arguments(), {"--make-grm-xchr"}));
    expect_usage_error("legacy modifier rejected", extend(base_arguments(), {"--sub-popu", "groups.txt"}));
    expect_usage_error("missing subpopulation file",
                       extend(base_arguments(), {"--subpopulation-file", "does_not_exist.txt"}));
    expect_usage_error("missing update-sex file",
                       extend(base_arguments(), {"--update-sex", "does_not_exist.txt"}));
    expect_usage_error("missing keep file", extend(base_arguments(), {"--keep", "does_not_exist.txt"}));
    expect_usage_error("build positional junk", extend(base_arguments(), {"junk"}));

    // --dominance alone (without --xchr) stays valid, mirroring the legacy
    // --make-grm-d triggers; --xchr alone stays valid as well.
    const cli::GrmParseResult dominance = parse(extend(base_arguments(), {"--dominance"}));
    check(dominance.should_run_, "dominance alone must parse: " + dominance.error_message_);
}

void check_help() {
    const cli::GrmParseResult root = parse({"grm", "--help"});
    check(!root.should_run_ && root.exit_code_ == 0, "root help: exit code 0 expected");
    check(!root.help_text_.empty(), "root help: help text expected");
    check(root.help_text_.find("build") != std::string::npos, "root help: mentions the actions");

    const cli::GrmParseResult build = parse({"grm", "build", "--help"});
    check(!build.should_run_ && build.exit_code_ == 0, "build help: exit code 0 expected");
    check(build.help_text_.find("--algorithm") != std::string::npos, "build help: lists --algorithm");
    check(build.help_text_.find("--output-format") != std::string::npos,
          "build help: lists --output-format");
    check(build.help_text_.find("--subpopulation-file") != std::string::npos,
          "build help: lists --subpopulation-file");

    const cli::GrmParseResult short_flag = parse({"grm", "build", "-h"});
    check(!short_flag.should_run_ && short_flag.exit_code_ == 0, "build -h: exit code 0 expected");

    // Help short-circuits the required options, the input rule and the
    // cross-option conflicts.
    const cli::GrmParseResult bare_build = parse({"grm", "build", "--xchr", "--dominance", "--help"});
    check(!bare_build.should_run_ && bare_build.exit_code_ == 0,
          "help wins over cross-option conflicts: exit code 0 expected");
}

} // namespace

int main() {
    TempFiles files;
    check_build_defaults();
    check_explicit_mapping(files);
    check_shared_flags(files);
    check_non_finite_rejections();
    check_usage_errors(files);
    check_help();

    if (failures != 0) {
        std::cerr << failures << " grm CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "grm CLI parser checks passed" << std::endl;
    return 0;
}
