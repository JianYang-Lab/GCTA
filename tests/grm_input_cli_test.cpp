// Parser unit tests for the typed `next grm` input operations. No check opens
// a run log or reads GRM data; temporary files exist only for CLI11's file
// validators.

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
    for (std::string& token : tokens) argv.push_back(token.data());
    return argv;
}

cli::GrmParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_grm_command(static_cast<int>(argv.size()), argv.data());
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

struct TempFiles {
    std::filesystem::path directory_ = "grm_input_cli_test_files";
    std::filesystem::path keep_;
    std::filesystem::path remove_;
    std::filesystem::path sex_;

    TempFiles() {
        std::filesystem::create_directories(directory_);
        keep_ = write("keep.txt", "F1 I0\nF1 I1\n");
        remove_ = write("remove.txt", "F1 I2\n");
        sex_ = write("sex.txt", "F1 I0 1\nF1 I1 2\nF1 I2 1\n");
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

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::GrmParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

void check_actions(const TempFiles& files) {
    const std::string keep = files.keep_.string();
    const std::string remove = files.remove_.string();
    const std::string sex = files.sex_.string();

    const cli::GrmParseResult convert = parse({"grm", "convert", "--grm", "source", "--out", "out"});
    check(convert.should_run_ && convert.command_.action_ == cli::GrmAction::Convert,
          "convert action: " + convert.error_message_);
    check(convert.command_.grm_.grm_file_ == "source" && convert.command_.grm_.input_binary_ &&
              convert.command_.output_binary_ && convert.command_.runtime_.out_ == "out",
          "convert defaults");

    const cli::GrmParseResult write = parse(
        {"grm", "write", "--mgrm", "list", "--out", "out", "--input-format", "gz",
         "--output-format", "gz", "--keep", keep, "--remove", remove, "--grm-adj", "0.1",
         "--dc", "1", "--update-sex", sex, "--threads", "4"});
    check(write.should_run_ && write.command_.action_ == cli::GrmAction::Write,
          "write action: " + write.error_message_);
    check(write.command_.grm_.multi_grm_ && !write.command_.grm_.input_binary_ &&
              !write.command_.output_binary_ && write.command_.grm_.keep_file_ == keep &&
              write.command_.grm_.remove_file_ == remove && write.command_.grm_.adjustment_factor_ == 0.1 &&
              write.command_.grm_.dosage_compensation_ == 1 && write.command_.grm_.sex_file_ == sex &&
              write.command_.runtime_.threads_ == 4,
          "write explicit mapping");

    const cli::GrmParseResult merge = parse({"grm", "merge", "--mgrm", "list", "--out", "out"});
    check(merge.should_run_ && merge.command_.action_ == cli::GrmAction::Merge &&
              merge.command_.grm_.multi_grm_,
          "merge action");
    const cli::GrmParseResult align = parse(
        {"grm", "align", "--mgrm", "list", "--out", "out", "--input-format", "gz"});
    check(align.should_run_ && align.command_.action_ == cli::GrmAction::Align &&
              !align.command_.grm_.input_binary_,
          "align action and input format");

    const cli::GrmParseResult prune = parse(
        {"grm", "prune-big-k", "--grm", "source", "--threshold", "0.25", "--out", "out",
         "--keep", keep, "--remove", remove, "--output-format", "gz"});
    check(prune.should_run_ && prune.command_.action_ == cli::GrmAction::PruneBigK &&
              prune.command_.big_k_threshold_ == 0.25 && prune.command_.grm_.keep_file_ == keep &&
              prune.command_.grm_.remove_file_ == remove && !prune.command_.output_binary_ &&
              !prune.command_.use_v2_module_ && !prune.command_.big_k_sparse_ &&
              !prune.command_.has_big_k_value_,
          "prune-big-k mapping");

    const cli::GrmParseResult pca = parse(
        {"grm", "pca", "3", "--grm", "source", "--out", "out", "--grm-cutoff", "0.5",
         "--keep", keep, "--remove", remove});
    check(pca.should_run_ && pca.command_.action_ == cli::GrmAction::Pca &&
              pca.command_.pc_count_ == 3 && pca.command_.grm_.cutoff_ == 0.5,
          "pca mapping");
    const cli::GrmParseResult pca_default = parse({"grm", "pca", "--grm", "source", "--out", "out"});
    check(pca_default.should_run_ && pca_default.command_.pc_count_ == 20, "pca default count");

    const cli::GrmParseResult cutoff = parse(
        {"grm", "cutoff", "--grm", "source", "--grm-cutoff", "0.5", "--cutoff-detail", "--out", "out"});
    check(cutoff.should_run_ && cutoff.command_.action_ == cli::GrmAction::Cutoff &&
              cutoff.command_.cutoff_detail_ && cutoff.command_.grm_.cutoff_ == 0.5,
          "cutoff mapping");
    const cli::GrmParseResult singleton = parse(
        {"grm", "singleton", "--grm", "source", "0.5", "--out", "out", "--keep", keep});
    check(singleton.should_run_ && singleton.command_.action_ == cli::GrmAction::Singleton &&
              singleton.command_.grm_.cutoff_ == 0.5 && singleton.command_.grm_.keep_file_ == keep,
          "singleton mapping");

    const cli::GrmParseResult unify = parse(
        {"grm", "unify", "--mgrm", "list", "--out", "out", "--keep", keep, "--remove", remove});
    check(unify.should_run_ && unify.command_.action_ == cli::GrmAction::Unify &&
              unify.command_.grm_.multi_grm_ && unify.command_.grm_.remove_file_ == remove,
          "unify mapping");
    const cli::GrmParseResult subtract = parse({"grm", "subtract", "--mgrm", "list", "--out", "out"});
    check(subtract.should_run_ && subtract.command_.action_ == cli::GrmAction::Subtract &&
              subtract.command_.grm_.multi_grm_,
          "subtract mapping");
}

void check_big_k_v2(const TempFiles& files) {
    const std::vector<std::string> base = {
        "grm", "prune-big-k", "--grm", "source", "--threshold", "0.05", "--out", "out"};

    const cli::GrmParseResult sparse = parse(extend(base, {"--sparse"}));
    check(sparse.should_run_ && sparse.command_.use_v2_module_ && sparse.command_.big_k_sparse_ &&
              !sparse.command_.has_big_k_value_,
          "sparse big-K selects the v2 pruner: " + sparse.error_message_);

    const cli::GrmParseResult valued = parse(extend(base, {"--set-value", "0.25"}));
    check(valued.should_run_ && valued.command_.use_v2_module_ && !valued.command_.big_k_sparse_ &&
              valued.command_.has_big_k_value_ && valued.command_.big_k_value_ == 0.25,
          "custom-valued dense big-K selects the v2 pruner: " + valued.error_message_);

    const cli::GrmParseResult sparse_valued = parse(extend(base, {"--sparse", "--set-value", "-0.5"}));
    check(sparse_valued.should_run_ && sparse_valued.command_.use_v2_module_ &&
              sparse_valued.command_.big_k_sparse_ && sparse_valued.command_.has_big_k_value_ &&
              sparse_valued.command_.big_k_value_ == -0.5,
          "sparse custom-valued big-K maps both modifiers: " + sparse_valued.error_message_);

    // The threshold range endpoints stay valid; they are the v2 pruning
    // cutoff, not only the dense threshold.
    const std::vector<std::string> zero = {"grm", "prune-big-k", "--grm", "source", "--out", "out"};
    const cli::GrmParseResult bounds = parse(extend(zero, {"--threshold", "0", "--sparse", "--set-value", "0"}));
    check(bounds.should_run_ && bounds.command_.big_k_threshold_ == 0.0 && bounds.command_.big_k_value_ == 0.0,
          "big-K threshold and custom value accept zero: " + bounds.error_message_);
    const cli::GrmParseResult one = parse(extend(zero, {"--threshold", "1"}));
    check(one.should_run_ && !one.command_.use_v2_module_,
          "the dense big-K threshold accepts one and stays on the legacy workflow: " + one.error_message_);

    // Sample filters ride along with the v2 pruner without changing its
    // selection; the dense default stays on the legacy workflow.
    const std::string keep = files.keep_.string();
    const std::string remove = files.remove_.string();
    const cli::GrmParseResult filtered =
        parse(extend(base, {"--sparse", "--set-value", "0.9", "--keep", keep, "--remove", remove}));
    check(filtered.should_run_ && filtered.command_.use_v2_module_ &&
              filtered.command_.grm_.keep_file_ == keep && filtered.command_.grm_.remove_file_ == remove,
          "the v2 pruner accepts the sample filters: " + filtered.error_message_);

    expect_usage_error("big-K threshold below range", extend(base, {"--threshold", "-0.1"}));
    expect_usage_error("big-K threshold above range", extend(base, {"--threshold", "1.5"}));
    expect_usage_error("big-K threshold junk", extend(base, {"--threshold", "0.05junk"}));
    expect_usage_error("big-K set-value junk", extend(base, {"--set-value", "0.5junk"}));
    expect_usage_error("big-K set-value without a value", extend(base, {"--set-value"}));
    expect_usage_error("custom big-K with gzip input",
                       extend(base, {"--set-value", "0.5", "--input-format", "gz"}));
}

void check_real_errors() {
    const std::vector<std::vector<std::string>> bases = {
        {"grm", "write", "--grm", "source", "--out", "out"},
        {"grm", "prune-big-k", "--grm", "source", "--out", "out"},
        {"grm", "pca", "--grm", "source", "--out", "out"},
        {"grm", "cutoff", "--grm", "source", "--out", "out"},
        {"grm", "singleton", "--grm", "source", "--out", "out"},
    };
    const std::vector<std::string> values = {"nan", "inf", "-inf"};
    for (const std::string& value : values) {
        expect_usage_error("write cutoff " + value, extend(bases[0], {"--grm-cutoff", value}));
        expect_usage_error("write adjustment " + value, extend(bases[0], {"--grm-adj", value}));
        expect_usage_error("big-K threshold " + value, extend(bases[1], {"--threshold", value}));
        expect_usage_error("pca cutoff " + value, extend(bases[2], {"--grm-cutoff", value}));
        expect_usage_error("cutoff " + value, extend(bases[3], {"--grm-cutoff", value}));
        expect_usage_error("singleton cutoff " + value, extend(bases[4], {value}));
        expect_usage_error("big-K custom value " + value,
                           extend(bases[1], {"--threshold", "0.05", "--set-value", value}));
    }
    expect_usage_error("write cutoff below range", extend(bases[0], {"--grm-cutoff", "-0.1"}));
    expect_usage_error("write cutoff above range", extend(bases[0], {"--grm-cutoff", "2.1"}));
    expect_usage_error("adjustment below range", extend(bases[0], {"--grm-adj", "-0.1"}));
    expect_usage_error("adjustment above range", extend(bases[0], {"--grm-adj", "1.1"}));
    expect_usage_error("big-K threshold below range", extend(bases[1], {"--threshold", "-0.1"}));
    expect_usage_error("big-K threshold above range", extend(bases[1], {"--threshold", "1.1"}));
}

void check_usage_errors(const TempFiles& files) {
    expect_usage_error("no action", {"grm"});
    expect_usage_error("unknown action", {"grm", "unknown", "--out", "out"});
    expect_usage_error("multiple actions", {"grm", "convert", "--grm", "a", "write", "--grm", "b", "--out", "out"});
    expect_usage_error("missing out", {"grm", "convert", "--grm", "source"});
    expect_usage_error("missing input", {"grm", "convert", "--out", "out"});
    expect_usage_error("both write inputs", {"grm", "write", "--grm", "a", "--mgrm", "b", "--out", "out"});
    expect_usage_error("both PCA inputs", {"grm", "pca", "--grm", "a", "--mgrm", "b", "--out", "out"});
    expect_usage_error("missing big-K threshold", {"grm", "prune-big-k", "--grm", "source", "--out", "out"});
    expect_usage_error("missing cutoff", {"grm", "cutoff", "--grm", "source", "--out", "out"});
    expect_usage_error("missing singleton cutoff", {"grm", "singleton", "--grm", "source", "--out", "out"});
    expect_usage_error("zero PCs", {"grm", "pca", "0", "--grm", "source", "--out", "out"});
    expect_usage_error("negative PCs", {"grm", "pca", "-1", "--grm", "source", "--out", "out"});
    expect_usage_error("dc without sex", {"grm", "write", "--grm", "source", "--dc", "1", "--out", "out"});
    expect_usage_error("write multi cutoff", {"grm", "write", "--mgrm", "list", "--grm-cutoff", "0.5", "--out", "out"});
    expect_usage_error("pca multi cutoff", {"grm", "pca", "--mgrm", "list", "--grm-cutoff", "0.5", "--out", "out"});
    expect_usage_error("bad input format", {"grm", "convert", "--grm", "source", "--input-format", "text", "--out", "out"});
    expect_usage_error("bad output format", {"grm", "merge", "--mgrm", "list", "--output-format", "text", "--out", "out"});
    expect_usage_error("zero threads", {"grm", "subtract", "--mgrm", "list", "--threads", "0", "--out", "out"});
    expect_usage_error("missing keep", {"grm", "unify", "--mgrm", "list", "--keep", "absent", "--out", "out"});
    expect_usage_error("legacy trigger rejected", {"grm", "write", "--grm", "source", "--make-grm", "--out", "out"});
    expect_usage_error("legacy singleton rejected", {"grm", "singleton", "--grm", "source", "--grm-singleton", "0.5", "--out", "out"});
    expect_usage_error("cutoff same input and output", {"grm", "cutoff", "--grm", "same", "--grm-cutoff", "0.5", "--out", "same"});
    expect_usage_error("singleton same input and output", {"grm", "singleton", "--grm", "same", "0.5", "--out", "same"});
    expect_usage_error("sparse big-K with explicit binary output",
                       {"grm", "prune-big-k", "--grm", "source", "--threshold", "0.05", "--sparse",
                        "--output-format", "binary", "--out", "out"});
    expect_usage_error("sparse big-K with gzip output",
                       {"grm", "prune-big-k", "--grm", "source", "--threshold", "0.05", "--sparse",
                        "--output-format", "gz", "--out", "out"});
    expect_usage_error("custom big-K with gzip output",
                       {"grm", "prune-big-k", "--grm", "source", "--threshold", "0.05", "--set-value", "0.5",
                        "--output-format", "gz", "--out", "out"});
    expect_usage_error("sparse big-K with gzip input",
                       {"grm", "prune-big-k", "--grm", "source", "--threshold", "0.05", "--sparse",
                        "--input-format", "gz", "--out", "out"});
    expect_usage_error("custom big-K same input and output",
                       {"grm", "prune-big-k", "--grm", "same", "--threshold", "0.05", "--set-value", "0.5",
                        "--out", "same"});

    const cli::GrmParseResult write = parse(
        {"grm", "write", "--grm", "source", "--dc", "0", "--update-sex", files.sex_.string(), "--out", "out"});
    check(write.should_run_, "dc with sex must parse: " + write.error_message_);
}

void check_help() {
    const std::vector<std::string> actions = {"convert", "write", "merge", "align", "prune-big-k",
                                              "pca", "cutoff", "singleton", "unify", "subtract"};
    for (const std::string& action : actions) {
        const cli::GrmParseResult result = parse({"grm", action, "--help"});
        check(!result.should_run_ && result.exit_code_ == 0 && result.error_message_.empty(),
              action + " help exit contract");
        check(result.help_text_.find(action) != std::string::npos, action + " help names its action");
    }
    const cli::GrmParseResult prune = parse({"grm", "prune-big-k", "--help"});
    check(prune.help_text_.find("--sparse") != std::string::npos &&
              prune.help_text_.find("--set-value") != std::string::npos,
          "big-K help lists the v2 modifiers");
    const cli::GrmParseResult conflict = parse({"grm", "write", "--dc", "1", "--help"});
    check(!conflict.should_run_ && conflict.exit_code_ == 0, "help wins over the dc/sex conflict");
}

} // namespace

int main() {
    TempFiles files;
    check_actions(files);
    check_big_k_v2(files);
    check_real_errors();
    check_usage_errors(files);
    check_help();
    if (failures != 0) {
        std::cerr << failures << " GRM input CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "GRM input CLI parser checks passed" << std::endl;
    return 0;
}
