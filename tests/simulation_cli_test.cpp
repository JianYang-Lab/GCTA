#include "cli/SimulationCli.h"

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
    for (std::string& token : tokens) argv.push_back(token.data());
    return argv;
}

cli::SimulationParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_simulation_command(static_cast<int>(argv.size()), argv.data());
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

struct TempFiles {
    std::filesystem::path directory_ = "simulation_cli_test_files";
    std::filesystem::path causal_;
    std::filesystem::path dose_;
    std::filesystem::path info_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;
    std::filesystem::path extract_;
    std::filesystem::path exclude_;
    std::filesystem::path reference_;
    std::filesystem::path frequency_;
    std::filesystem::path rsq_;

    TempFiles() {
        std::filesystem::create_directories(directory_);
        causal_ = write("causal.txt", "rs1 0.2\n");
        dose_ = write("dose.txt", "F1:I1 DOSE 0.2\n");
        info_ = write("info.txt", "SNP A1 A2 0 0 0 Rsq\nrs1 A G 0 0 0 0.9\n");
        keep_ = write("keep.txt", "F1 I1\n");
        remove_ = write("remove.txt", "F1 I2\n");
        extract_ = write("extract.txt", "rs1\n");
        exclude_ = write("exclude.txt", "rs2\n");
        reference_ = write("reference.txt", "rs1 A\n");
        frequency_ = write("frequency.txt", "rs1 0.2\n");
        rsq_ = write("rsq.txt", "rs1 0.9\n");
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
    const cli::SimulationParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly runnable");
    check(result.exit_code_ == 2, label + ": expected exit 2");
    check(!result.error_message_.empty(), label + ": empty error");
    check(result.help_text_.empty(), label + ": unexpected help");
}

std::vector<std::string> qt_base(const TempFiles& files) {
    return {"simu", "qt", "--bfile", "data", "--causal", files.causal_.string(), "--out", "out"};
}

std::vector<std::string> cc_base(const TempFiles& files) {
    return {"simu", "cc", "20", "30", "--bfile", "data", "--causal", files.causal_.string(), "--out", "out"};
}

void check_defaults(const TempFiles& files) {
    const cli::SimulationParseResult qt = parse(qt_base(files));
    if (!check(qt.should_run_, "qt defaults: " + qt.error_message_)) return;
    check(qt.command_.action_ == cli::SimulationAction::Qt, "qt action");
    check(qt.command_.case_count_ == 0 && qt.command_.control_count_ == 0, "qt counts");
    check(qt.command_.replicates_ == 1, "rep default");
    check(qt.command_.heritability_ == 0.1, "hsq default");
    check(qt.command_.prevalence_ == 0.1, "prevalence default");
    check(!qt.command_.seed_set_ && qt.command_.seed_ == 0, "unset seed marker");
    check(qt.command_.effect_model_ == 0, "effect model default");
    check(!qt.command_.em_bayes_b_ && !qt.command_.output_causal_, "emb defaults");
    check(qt.command_.input_.autosome_num_ == 22, "autosome count default");
    check(qt.command_.runtime_.threads_ == 0, "threads default");

    const cli::SimulationParseResult cc = parse(cc_base(files));
    if (!check(cc.should_run_, "cc defaults: " + cc.error_message_)) return;
    check(cc.command_.action_ == cli::SimulationAction::Cc, "cc action");
    check(cc.command_.case_count_ == 20 && cc.command_.control_count_ == 30, "cc positional counts");
}

void check_explicit(const TempFiles& files) {
    const std::vector<std::string> arguments = {
        "simu", "cc", "25", "35", "--mbfile", "inputs.txt", "--causal", files.causal_.string(),
        "--out", "result", "--rep", "3", "--hsq", "0.4", "--prevalence", "0.2", "--seed", "12345",
        "--effect-model", "1", "--em-bayes-b", "--output-causal", "--keep", files.keep_.string(),
        "--remove", files.remove_.string(), "--extract", files.extract_.string(), "--exclude", files.exclude_.string(),
        "--update-ref-allele", files.reference_.string(), "--update-freq", files.frequency_.string(),
        "--autosome-num", "30", "--maf", "0.05", "--max-maf", "0.4", "--threads", "4"};
    const cli::SimulationParseResult result = parse(arguments);
    if (!check(result.should_run_, "explicit: " + result.error_message_)) return;
    const cli::SimulationCommand& command = result.command_;
    check(command.case_count_ == 25 && command.control_count_ == 35, "explicit counts");
    check(command.input_.mbfile_ == "inputs.txt", "explicit mbfile");
    check(command.replicates_ == 3 && command.heritability_ == 0.4 && command.prevalence_ == 0.2,
          "explicit real parameters");
    check(command.seed_set_ && command.seed_ == 12345, "explicit seed");
    check(command.effect_model_ == 1 && command.em_bayes_b_ && command.output_causal_, "explicit emb options");
    check(command.input_.keep_file_ == files.keep_ && command.input_.remove_file_ == files.remove_,
          "explicit sample filters");
    check(command.input_.extract_file_ == files.extract_ && command.input_.exclude_file_ == files.exclude_,
          "explicit marker filters");
    check(command.input_.update_ref_allele_file_ == files.reference_ &&
              command.input_.update_freq_file_ == files.frequency_,
          "explicit updates");
    check(command.input_.autosome_num_ == 30 && command.input_.maf_ == 0.05 && command.input_.max_maf_ == 0.4,
          "explicit shared numeric options");
    check(command.runtime_.threads_ == 4 && command.runtime_.out_ == "result", "explicit runtime");
}

void check_errors(const TempFiles& files) {
    expect_usage_error("no action", {"simu"});
    expect_usage_error("unknown action", {"simu", "other"});
    expect_usage_error("qt missing out", {"simu", "qt", "--bfile", "data", "--causal", files.causal_.string()});
    expect_usage_error("qt missing input", {"simu", "qt", "--causal", files.causal_.string(), "--out", "out"});
    expect_usage_error("qt missing causal", {"simu", "qt", "--bfile", "data", "--out", "out"});
    expect_usage_error("both inputs", extend(qt_base(files), {"--mbfile", "list"}));
    expect_usage_error("cases below minimum", {"simu", "cc", "9", "20", "--bfile", "data", "--causal", files.causal_.string(), "--out", "out"});
    expect_usage_error("controls below minimum", {"simu", "cc", "20", "9", "--bfile", "data", "--causal", files.causal_.string(), "--out", "out"});
    expect_usage_error("missing cc counts", {"simu", "cc", "--bfile", "data", "--causal", files.causal_.string(), "--out", "out"});
    expect_usage_error("rep range", extend(qt_base(files), {"--rep", "0"}));
    expect_usage_error("hsq range", extend(qt_base(files), {"--hsq", "1.1"}));
    expect_usage_error("prevalence range", extend(cc_base(files), {"--prevalence", "0.6"}));
    expect_usage_error("prevalence on qt", extend(qt_base(files), {"--prevalence", "0.2"}));
    expect_usage_error("seed range", extend(qt_base(files), {"--seed", "100"}));
    expect_usage_error("effect model range", extend(qt_base(files), {"--effect-model", "2"}));
    expect_usage_error("output causal without emb", extend(qt_base(files), {"--output-causal"}));
    expect_usage_error("legacy trigger", extend(qt_base(files), {"--simu-qt"}));
    expect_usage_error("legacy modifier", extend(qt_base(files), {"--simu-rep", "2"}));
    expect_usage_error("missing causal file", {"simu", "qt", "--bfile", "data", "--causal", "absent", "--out", "out"});
    expect_usage_error("dosage rejected", extend(qt_base(files), {"--dosage-mach", files.dose_.string(), files.info_.string()}));
    expect_usage_error("imput-rsq rejected", extend(qt_base(files), {"--imput-rsq", "0.8"}));
}

void check_non_finite(const TempFiles& files) {
    for (const std::string& value : {"nan", "inf", "-inf"}) {
        expect_usage_error("hsq " + value, extend(qt_base(files), {"--hsq", value}));
        expect_usage_error("prevalence " + value, extend(cc_base(files), {"--prevalence", value}));
        expect_usage_error("maf " + value, extend(qt_base(files), {"--maf", value}));
        expect_usage_error("max-maf " + value, extend(qt_base(files), {"--max-maf", value}));
        expect_usage_error("seed " + value, extend(qt_base(files), {"--seed", value}));
    }
    expect_usage_error("max-maf above half", extend(qt_base(files), {"--max-maf", "0.6"}));
    expect_usage_error("maf above max-maf",
                       extend(qt_base(files), {"--maf", "0.4", "--max-maf", "0.2"}));
}

void check_region_filters(const TempFiles& files) {
    const cli::SimulationParseResult qt = parse(extend(
        qt_base(files),
        {"--extract-snp", "rs1", "--exclude-region-snp", "rs2", "25", "--extract-region-bp", "2",
         "1000", "25", "--exclude-region-bp", "3", "2000", "25"}));
    if (check(qt.should_run_, "regions qt: " + qt.error_message_)) {
        const cli::RegionFilterOptions& region = qt.command_.region_;
        check(region.extract_snp_ == "rs1", "regions qt: extract-snp");
        check(region.exclude_region_snp_ == "rs2" && region.exclude_region_snp_kb_ == 25,
              "regions qt: exclude-region-snp keeps kb");
        check(region.extract_region_chr_ == 2 && region.extract_region_bp_ == 1000 &&
                  region.extract_region_kb_ == 25,
              "regions qt: extract-region-bp keeps bp and kb");
        check(region.exclude_region_chr_ == 3 && region.exclude_region_bp_ == 2000 &&
                  region.exclude_region_kb_ == 25,
              "regions qt: exclude-region-bp keeps bp and kb");
    }
    const cli::SimulationParseResult cc =
        parse(extend(cc_base(files), {"--exclude-snp", "rs2", "--extract-region-snp", "rs1", "50"}));
    check(cc.should_run_ && cc.command_.region_.exclude_snp_ == "rs2" &&
              cc.command_.region_.extract_region_snp_ == "rs1" &&
              cc.command_.region_.extract_region_snp_kb_ == 50,
          "regions cc: the shared filters parse: " + cc.error_message_);

    expect_usage_error("regions extract conflict",
                       extend(qt_base(files), {"--extract-snp", "rs1", "--extract-region-snp", "rs1", "2"}));
    expect_usage_error("regions exclude conflict",
                       extend(qt_base(files), {"--exclude-snp", "rs1", "--exclude-region-snp", "rs1", "2"}));
    expect_usage_error("regions window zero", extend(qt_base(files), {"--extract-region-snp", "rs1", "0"}));
    expect_usage_error("regions window high", extend(qt_base(files), {"--extract-region-snp", "rs1", "100001"}));
    expect_usage_error("regions window not integer",
                       extend(qt_base(files), {"--extract-region-snp", "rs1", "abc"}));
    expect_usage_error("regions chromosome zero",
                       extend(qt_base(files), {"--extract-region-bp", "0", "100", "2"}));
    expect_usage_error("regions chromosome high",
                       extend(cc_base(files), {"--exclude-region-bp", "101", "100", "2"}));
    expect_usage_error("regions window mismatch",
                       extend(qt_base(files), {"--extract-region-snp", "rs1", "2",
                                               "--exclude-region-bp", "1", "100", "3"}));

    const std::vector<std::string> dosage_base = {
        "simu", "qt", "--dosage-mach", files.dose_.string(), files.info_.string(),
        "--causal", files.causal_.string(), "--out", "out"};
    for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp"}) {
        expect_usage_error("regions dosage " + flag, extend(dosage_base, {flag, "rs1", "2"}));
    }
    for (const std::string& flag : {"--extract-region-bp", "--exclude-region-bp"}) {
        expect_usage_error("regions dosage " + flag, extend(dosage_base, {flag, "1", "100", "2"}));
    }
    const cli::SimulationParseResult dosage_snp = parse(extend(dosage_base, {"--extract-snp", "rs1"}));
    check(dosage_snp.should_run_ && dosage_snp.command_.region_.extract_snp_ == "rs1",
          "regions dosage: the single-SNP pair stays available");
}

void check_help() {
    for (const std::vector<std::string>& arguments : std::vector<std::vector<std::string>>{
             {"simu", "--help"}, {"simu", "qt", "--help"}, {"simu", "cc", "--help"}}) {
        const cli::SimulationParseResult result = parse(arguments);
        check(!result.should_run_ && result.exit_code_ == 0, "help exit 0");
        check(!result.help_text_.empty(), "help text");
    }
}

} // namespace

int main() {
    TempFiles files;
    check_defaults(files);
    check_explicit(files);
    check_errors(files);
    check_non_finite(files);
    check_region_filters(files);
    check_help();
    if (failures != 0) {
        std::cerr << failures << " simulation CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "simulation CLI parser checks passed" << std::endl;
    return 0;
}
