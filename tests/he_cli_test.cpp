// Parser unit tests for the migration-period `next he` command tree. The
// tests only exercise cli::parse_he_command: every usage error must come back
// as exit code 2 without touching the logger, and help must come back as
// exit code 0, both before any data file is read.

#include "cli/HeCli.h"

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

cli::HeParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_he_command(static_cast<int>(argv.size()), argv.data());
}

// The ExistingFile validators need real files; they live in a directory under
// the ctest working directory (unique per build) and are removed when the
// guard goes out of scope.
struct TempFiles {
    std::filesystem::path directory_;
    std::filesystem::path pheno_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;

    TempFiles() : directory_(std::filesystem::path("he_cli_test_files")) {
        std::filesystem::create_directories(directory_);
        pheno_ = write("pheno.txt", "F1 I1 0.5\n");
        keep_ = write("keep.txt", "F1 I1\n");
        remove_ = write("remove.txt", "F1 I2\n");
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

// The default arguments reference the phenotype file created by TempFiles;
// the guard is constructed before any parse call, so the path is valid.
std::string pheno_text;

std::vector<std::string> base_arguments() {
    return {"he", "univariate", "--grm", "grm", "--pheno", pheno_text, "--out", "out"};
}

std::vector<std::string> bivariate_base_arguments() {
    return {"he", "bivariate", "--grm", "grm", "--pheno", pheno_text, "--out", "out"};
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::HeParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

void check_defaults() {
    const cli::HeParseResult result = parse(base_arguments());
    if (!check(result.should_run_, "defaults: parse unexpectedly failed: " + result.error_message_)) return;
    const cli::HeCommand& command = result.command_;
    check(command.action_ == cli::HeAction::Univariate, "defaults: wrong action");
    check(command.grm_.grm_file_ == "grm", "defaults: grm prefix");
    check(!command.grm_.multi_grm_, "defaults: single GRM");
    check(command.grm_.input_binary_, "defaults: binary GRM input");
    check(command.grm_.cutoff_ == -2.0, "defaults: grm-cutoff unset");
    check(command.grm_.adjustment_factor_ == -2.0, "defaults: grm-adj unset");
    check(command.grm_.dosage_compensation_ == -2, "defaults: dc unset");
    check(command.grm_.sex_file_.empty(), "defaults: update-sex unset");
    check(command.grm_.keep_file_.empty() && command.grm_.remove_file_.empty(),
          "defaults: keep/remove unset");
    check(command.pheno_.phenotype_file_ == pheno_text, "defaults: pheno");
    check(command.pheno_.selected_trait_ == 1, "defaults: univariate analyses trait 1");
    check(command.pheno_.quantitative_covariate_file_.empty(), "defaults: qcovar unset");
    check(command.pheno_.covariate_file_.empty(), "defaults: covar unset");
    check(command.second_trait_ == 2, "defaults: second trait default");
    check(command.runtime_.threads_ == 0, "defaults: threads follow the environment");
    check(command.runtime_.out_ == "out", "defaults: out");
}

void check_explicit_mapping(const TempFiles& files) {
    const cli::HeParseResult mgrm =
        parse({"he", "univariate", "--mgrm", "grms.txt", "--pheno", pheno_text, "--mpheno", "2",
               "--keep", path_text(files.keep_), "--remove", path_text(files.remove_), "--out", "out",
               "--threads", "4"});
    if (!check(mgrm.should_run_, "explicit: parse unexpectedly failed: " + mgrm.error_message_)) return;
    const cli::HeCommand& command = mgrm.command_;
    check(command.grm_.multi_grm_ && command.grm_.grm_file_ == "grms.txt", "explicit: mgrm list");
    check(command.grm_.input_binary_, "explicit: the HE regressions read binary GRM streams");
    check(command.grm_.keep_file_ == path_text(files.keep_), "explicit: keep");
    check(command.grm_.remove_file_ == path_text(files.remove_), "explicit: remove");
    check(command.pheno_.phenotype_file_ == pheno_text, "explicit: pheno");
    check(command.pheno_.selected_trait_ == 2, "explicit: mpheno selects the trait column");
    check(command.runtime_.threads_ == 4, "explicit: threads");
    check(command.runtime_.out_ == "out", "explicit: out");

    // The trait column defaults to 1 without --mpheno, exactly like the bare
    // legacy --HEreg.
    const cli::HeParseResult default_trait = parse(
        {"he", "univariate", "--grm", "grm", "--pheno", pheno_text, "--out", "out"});
    check(default_trait.should_run_ && default_trait.command_.pheno_.selected_trait_ == 1,
          "explicit: the trait column defaults to 1");
}

void check_bivariate_traits() {
    // The trait pair is positional: omitted means traits 1 and 2, exactly
    // like the bare legacy --HEreg-bivar; exactly two integers >= 1 and
    // different are accepted when given.
    const cli::HeParseResult defaults = parse(bivariate_base_arguments());
    if (!check(defaults.should_run_,
               "bivariate defaults: parse unexpectedly failed: " + defaults.error_message_))
        return;
    check(defaults.command_.action_ == cli::HeAction::Bivariate, "bivariate defaults: wrong action");
    check(defaults.command_.pheno_.selected_trait_ == 1 && defaults.command_.second_trait_ == 2,
          "bivariate defaults: traits 1 and 2");

    const cli::HeParseResult explicit_traits = parse(extend(bivariate_base_arguments(), {"3", "1"}));
    check(explicit_traits.should_run_ && explicit_traits.command_.pheno_.selected_trait_ == 3 &&
              explicit_traits.command_.second_trait_ == 1,
          "bivariate traits: the positional pair fills the trait columns in order");

    expect_usage_error("bivariate one trait", extend(bivariate_base_arguments(), {"2"}));
    expect_usage_error("bivariate same traits", extend(bivariate_base_arguments(), {"2", "2"}));
    expect_usage_error("bivariate zero trait", extend(bivariate_base_arguments(), {"0", "2"}));
    expect_usage_error("bivariate negative trait", extend(bivariate_base_arguments(), {"1", "-2"}));
    expect_usage_error("bivariate trait not a number", extend(bivariate_base_arguments(), {"x", "2"}));
    expect_usage_error("bivariate three traits", extend(bivariate_base_arguments(), {"1", "2", "3"}));
}

void check_usage_errors(const TempFiles& files) {
    expect_usage_error("missing out", {"he", "univariate", "--grm", "grm", "--pheno", "pheno.txt"});
    expect_usage_error("missing pheno", {"he", "univariate", "--grm", "grm", "--out", "out"});
    expect_usage_error("no grm input", {"he", "univariate", "--pheno", "pheno.txt", "--out", "out"});
    expect_usage_error("both grm inputs",
                       {"he", "univariate", "--grm", "grm", "--mgrm", "grms.txt", "--pheno",
                        "pheno.txt", "--out", "out"});
    expect_usage_error("no action", {"he", "--grm", "grm", "--pheno", "pheno.txt", "--out", "out"});
    expect_usage_error("unknown action", {"he", "trivariate", "--grm", "grm", "--pheno", "pheno.txt",
                                          "--out", "out"});
    expect_usage_error("unknown option", extend(base_arguments(), {"--nope"}));
    expect_usage_error("two actions", {"he", "univariate", "bivariate", "--grm", "grm", "--pheno",
                                       pheno_text, "--out", "out"});
    expect_usage_error("univariate positional junk", extend(base_arguments(), {"junk"}));
    expect_usage_error("legacy univariate trigger rejected", extend(base_arguments(), {"--HEreg"}));
    expect_usage_error("legacy bivariate trigger rejected",
                       extend(bivariate_base_arguments(), {"--HEreg-bivar", "1", "2"}));
    expect_usage_error("legacy mlma rejected", extend(base_arguments(), {"--mlma"}));
    expect_usage_error("legacy reml rejected", extend(base_arguments(), {"--reml"}));
    expect_usage_error("genotype input rejected", extend(base_arguments(), {"--bfile", "data"}));
    expect_usage_error("genotype list rejected", extend(base_arguments(), {"--mbfile", "data.txt"}));
    // The HE regressions accept no format, manipulation, covariate, trait
    // column or solver spellings.
    expect_usage_error("input-format rejected", extend(base_arguments(), {"--input-format", "gz"}));
    expect_usage_error("grm-cutoff rejected", extend(base_arguments(), {"--grm-cutoff", "0.5"}));
    expect_usage_error("grm-adj rejected", extend(base_arguments(), {"--grm-adj", "0.5"}));
    expect_usage_error("dc rejected", extend(base_arguments(), {"--dc", "1"}));
    expect_usage_error("update-sex rejected", extend(base_arguments(), {"--update-sex", "sex.txt"}));
    expect_usage_error("qcovar rejected", extend(base_arguments(), {"--qcovar", "q.txt"}));
    expect_usage_error("covar rejected", extend(base_arguments(), {"--covar", "c.txt"}));
    expect_usage_error("algorithm rejected", extend(base_arguments(), {"--algorithm", "1"}));
    expect_usage_error("prevalence rejected", extend(base_arguments(), {"--prevalence", "0.5"}));
    expect_usage_error("no-lrt rejected", extend(base_arguments(), {"--no-lrt"}));
    expect_usage_error("bivariate mpheno rejected",
                       extend(bivariate_base_arguments(), {"--mpheno", "2"}));
    expect_usage_error("bivariate input-format rejected",
                       extend(bivariate_base_arguments(), {"--input-format", "gz"}));
    expect_usage_error("mpheno zero", extend(base_arguments(), {"--mpheno", "0"}));
    expect_usage_error("mpheno negative", extend(base_arguments(), {"--mpheno", "-1"}));
    expect_usage_error("mpheno not a number", extend(base_arguments(), {"--mpheno", "x"}));
    expect_usage_error("threads zero", extend(base_arguments(), {"--threads", "0"}));
    expect_usage_error("threads above ceiling", extend(base_arguments(), {"--threads", "1001"}));
    expect_usage_error("missing pheno file",
                       extend({"he", "univariate", "--grm", "grm", "--out", "out"},
                              {"--pheno", "does_not_exist.txt"}));
    expect_usage_error("missing keep file", extend(base_arguments(), {"--keep", "missing.txt"}));
    expect_usage_error("missing remove file", extend(base_arguments(), {"--remove", "missing.txt"}));

    // The accepted spellings with real files stay valid.
    const cli::HeParseResult filters =
        parse(extend(base_arguments(), {"--keep", path_text(files.keep_), "--remove",
                                        path_text(files.remove_)}));
    check(filters.should_run_, "keep/remove with real files must parse: " + filters.error_message_);
}

void check_help() {
    const cli::HeParseResult root = parse({"he", "--help"});
    check(!root.should_run_ && root.exit_code_ == 0, "root help: exit code 0 expected");
    check(!root.help_text_.empty(), "root help: help text expected");
    check(root.help_text_.find("univariate") != std::string::npos, "root help: mentions the action");

    const cli::HeParseResult univariate = parse({"he", "univariate", "--help"});
    check(!univariate.should_run_ && univariate.exit_code_ == 0,
          "univariate help: exit code 0 expected");
    check(univariate.help_text_.find("--grm") != std::string::npos,
          "univariate help: lists --grm");
    check(univariate.help_text_.find("--mgrm") != std::string::npos,
          "univariate help: lists --mgrm");
    check(univariate.help_text_.find("--pheno") != std::string::npos,
          "univariate help: lists --pheno");
    check(univariate.help_text_.find("--keep") != std::string::npos,
          "univariate help: lists --keep");
    check(univariate.help_text_.find("--remove") != std::string::npos,
          "univariate help: lists --remove");
    check(univariate.help_text_.find("--out") != std::string::npos,
          "univariate help: lists --out");
    check(univariate.help_text_.find("--threads") != std::string::npos,
          "univariate help: lists --threads");
    check(univariate.help_text_.find("--input-format") == std::string::npos,
          "univariate help: no --input-format (binary GRM only)");
    check(univariate.help_text_.find("--grm-cutoff") == std::string::npos,
          "univariate help: no --grm-cutoff");
    check(univariate.help_text_.find("--mpheno") != std::string::npos,
          "univariate help: lists --mpheno");
    check(univariate.help_text_.find("--prevalence") == std::string::npos,
          "univariate help: no REML solver spellings");
    check(univariate.help_text_.find("--HEreg") == std::string::npos,
          "univariate help: no legacy spellings");

    const cli::HeParseResult short_flag = parse({"he", "univariate", "-h"});
    check(!short_flag.should_run_ && short_flag.exit_code_ == 0,
          "univariate -h: exit code 0 expected");

    // Help short-circuits the required options and the input rule.
    const cli::HeParseResult bare = parse({"he", "univariate", "--help"});
    check(!bare.should_run_ && bare.exit_code_ == 0, "bare help: exit code 0 expected");

    const cli::HeParseResult bivariate = parse({"he", "bivariate", "--help"});
    check(!bivariate.should_run_ && bivariate.exit_code_ == 0,
          "bivariate help: exit code 0 expected");
    check(bivariate.help_text_.find("traits") != std::string::npos,
          "bivariate help: mentions the trait positions");
    check(bivariate.help_text_.find("--mpheno") == std::string::npos,
          "bivariate help: no --mpheno (the trait pair is positional)");
    check(bivariate.help_text_.find("--HEreg") == std::string::npos,
          "bivariate help: no legacy spellings");

    const cli::HeParseResult root_twice = parse({"he", "--help"});
    check(root_twice.help_text_.find("bivariate") != std::string::npos,
          "root help: mentions both actions");
}

} // namespace

int main() {
    TempFiles files;
    pheno_text = path_text(files.pheno_);
    check_defaults();
    check_explicit_mapping(files);
    check_bivariate_traits();
    check_usage_errors(files);
    check_help();

    if (failures != 0) {
        std::cerr << failures << " he CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "he CLI parser checks passed" << std::endl;
    return 0;
}
