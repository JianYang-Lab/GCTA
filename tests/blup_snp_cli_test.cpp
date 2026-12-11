// Parser unit tests for the migration-period `next blup-snp` command. The
// tests only exercise cli::parse_blup_snp_command: every usage error must
// come back as exit code 2 without touching the logger, and help must come
// back as exit code 0, both before any data file is read.

#include "cli/BlupSnpCli.h"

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

cli::BlupSnpParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_blup_snp_command(static_cast<int>(argv.size()), argv.data());
}

// The ExistingFile validators need real files; they live in a directory under
// the ctest working directory (unique per build) and are removed when the
// guard goes out of scope.
struct TempFiles {
    std::filesystem::path directory_;
    std::filesystem::path indi_blup_;
    std::filesystem::path dose_;
    std::filesystem::path info_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;
    std::filesystem::path extract_;
    std::filesystem::path exclude_;
    std::filesystem::path ref_allele_;
    std::filesystem::path freq_;
    std::filesystem::path sex_;

    TempFiles() : directory_(std::filesystem::path("blup_snp_cli_test_files")) {
        std::filesystem::create_directories(directory_);
        indi_blup_ = write("individual.blup", "F1 I0 0.5 0.1\nF1 I1 -0.25 0.1\n");
        dose_ = write("dose.txt", "F1:I0 DOSE 0.0 1.0\n");
        info_ = write("info.txt", "SNP A1 A2 0 0 0 Rsq\nrs1 A G 0 0 0 0.9\n");
        keep_ = write("keep.txt", "F1 I0\n");
        remove_ = write("remove.txt", "F1 I1\n");
        extract_ = write("extract.txt", "rs1\n");
        exclude_ = write("exclude.txt", "rs2\n");
        ref_allele_ = write("ref.txt", "rs1 A G 0.3\n");
        freq_ = write("freq.txt", "rs1 0.3\n");
        sex_ = write("sex.txt", "F1 I0 1\nF1 I1 2\n");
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

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

cli::BlupSnpParseResult expect_ok(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::BlupSnpParseResult result = parse(arguments);
    check(result.should_run_, label + ": parse unexpectedly failed: " + result.error_message_);
    check(result.exit_code_ == 0, label + ": exit code should stay 0 on a run");
    check(result.error_message_.empty(), label + ": error message should be empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
    return result;
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::BlupSnpParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

void check_defaults(const TempFiles& files) {
    const cli::BlupSnpParseResult result =
        expect_ok("defaults", {"blup-snp", path_text(files.indi_blup_), "--bfile", "data", "--out", "out"});
    const cli::BlupSnpCommand& command = result.command_;
    check(command.indi_blup_file_ == path_text(files.indi_blup_), "defaults: indi-blup positional");
    check(command.runtime_.out_ == "out", "defaults: out");
    check(command.runtime_.threads_ == 0, "defaults: threads should follow the environment");
    check(command.input_.bfile_ == "data", "defaults: bfile");
    check(command.input_.mbfile_.empty(), "defaults: mbfile should stay empty");
    check(command.input_.chr_ == 0 && !command.input_.autosome_, "defaults: chromosome filters off");
    check(command.input_.maf_ == 0.0 && command.input_.max_maf_ == 0.0, "defaults: maf filters off");
    check(command.input_.update_sex_file_.empty(), "defaults: update-sex should stay empty");
    check(command.input_.autosome_num_ == 22, "defaults: autosome number default");
    check(command.dosage_.format_ == cli::DosageFormat::Mach, "defaults: dosage format default");
    check(command.dosage_.dose_file_.empty() && command.dosage_.info_file_.empty(),
          "defaults: dosage files should stay empty");
    check(command.dosage_.imput_rsq_ == 0.0, "defaults: imput rsq should stay 0");
    check(command.dosage_.update_imput_rsq_file_.empty(), "defaults: update-imput-rsq should stay empty");

    const cli::BlupSnpParseResult trailing =
        expect_ok("positional after options", {"blup-snp", "--bfile", "data", "--out", "out", path_text(files.indi_blup_)});
    check(trailing.command_.indi_blup_file_ == path_text(files.indi_blup_),
          "positional after options: indi-blup positional");
}

void check_explicit_options(const TempFiles& files) {
    const cli::BlupSnpParseResult result =
        expect_ok("explicit options", {"blup-snp", path_text(files.indi_blup_), "--mbfile", "sets.list",
                                       "--out", "out", "--threads", "4",
                                       "--keep", path_text(files.keep_), "--remove", path_text(files.remove_),
                                       "--extract", path_text(files.extract_), "--exclude", path_text(files.exclude_),
                                       "--chr", "5", "--autosome", "--maf", "0.05", "--max-maf", "0.4",
                                       "--update-ref-allele", path_text(files.ref_allele_),
                                       "--update-freq", path_text(files.freq_),
                                       "--update-sex", path_text(files.sex_),
                                       "--autosome-num", "30"});
    const cli::BlupSnpCommand& command = result.command_;
    check(command.input_.mbfile_ == "sets.list", "explicit options: mbfile");
    check(command.runtime_.threads_ == 4, "explicit options: threads");
    check(command.input_.keep_file_ == path_text(files.keep_), "explicit options: keep");
    check(command.input_.remove_file_ == path_text(files.remove_), "explicit options: remove");
    check(command.input_.extract_file_ == path_text(files.extract_), "explicit options: extract");
    check(command.input_.exclude_file_ == path_text(files.exclude_), "explicit options: exclude");
    check(command.input_.chr_ == 5 && command.input_.autosome_, "explicit options: chromosome filters");
    check(command.input_.maf_ == 0.05 && command.input_.max_maf_ == 0.4, "explicit options: maf filters");
    check(command.input_.update_ref_allele_file_ == path_text(files.ref_allele_),
          "explicit options: update-ref-allele");
    check(command.input_.update_freq_file_ == path_text(files.freq_), "explicit options: update-freq");
    check(command.input_.update_sex_file_ == path_text(files.sex_), "explicit options: update-sex");
    check(command.input_.autosome_num_ == 30, "explicit options: autosome number");
}

void check_dosage_sources(const TempFiles& files) {
    const std::string blup = path_text(files.indi_blup_);
    const std::string dose = path_text(files.dose_);
    const std::string info = path_text(files.info_);

    const cli::BlupSnpParseResult mach =
        expect_ok("mach source", {"blup-snp", blup, "--dosage-mach", dose, info, "--out", "out",
                                  "--imput-rsq", "0.4"});
    check(mach.command_.dosage_.format_ == cli::DosageFormat::Mach, "mach source: format");
    check(mach.command_.dosage_.dose_file_ == dose && mach.command_.dosage_.info_file_ == info,
          "mach source: dosage files");
    check(mach.command_.dosage_.imput_rsq_ == 0.4, "mach source: imput-rsq");
    check(mach.command_.input_.bfile_.empty() && mach.command_.input_.mbfile_.empty(),
          "mach source: no PLINK input");

    const cli::BlupSnpParseResult mach_gz =
        expect_ok("mach-gz source", {"blup-snp", blup, "--dosage-mach-gz", dose, info, "--out", "out",
                                     "--update-imput-rsq", path_text(files.freq_)});
    check(mach_gz.command_.dosage_.format_ == cli::DosageFormat::MachGz, "mach-gz source: format");
    check(mach_gz.command_.dosage_.dose_file_ == dose && mach_gz.command_.dosage_.info_file_ == info,
          "mach-gz source: dosage files");
    check(mach_gz.command_.dosage_.update_imput_rsq_file_ == path_text(files.freq_),
          "mach-gz source: update-imput-rsq");

    const cli::BlupSnpParseResult beagle =
        expect_ok("beagle source", {"blup-snp", blup, "--dosage-beagle", dose, info, "--out", "out"});
    check(beagle.command_.dosage_.format_ == cli::DosageFormat::Beagle, "beagle source: format");
    check(beagle.command_.dosage_.dose_file_ == dose && beagle.command_.dosage_.info_file_ == info,
          "beagle source: dosage files");

    const cli::BlupSnpParseResult imput_lower =
        expect_ok("imput-rsq lower boundary", {"blup-snp", blup, "--dosage-mach", dose, info, "--out", "out",
                                               "--imput-rsq", "0"});
    check(imput_lower.command_.dosage_.imput_rsq_ == 0.0, "imput-rsq lower boundary: value");
    const cli::BlupSnpParseResult imput_upper =
        expect_ok("imput-rsq upper boundary", {"blup-snp", blup, "--dosage-mach", dose, info, "--out", "out",
                                               "--imput-rsq", "1"});
    check(imput_upper.command_.dosage_.imput_rsq_ == 1.0, "imput-rsq upper boundary: value");
}

void check_positional_arguments(const TempFiles& files) {
    const std::string blup = path_text(files.indi_blup_);

    expect_usage_error("missing indi-blup", {"blup-snp", "--bfile", "data", "--out", "out"});
    expect_usage_error("extra positional", {"blup-snp", blup, "junk", "--bfile", "data", "--out", "out"});
    expect_usage_error("missing indi-blup file", {"blup-snp", "does_not_exist.blup", "--bfile", "data", "--out", "out"});
}

void check_non_finite_rejections(const TempFiles& files) {
    const std::string blup = path_text(files.indi_blup_);
    const std::string dose = path_text(files.dose_);
    const std::string info = path_text(files.info_);
    const std::vector<std::string> base = {"blup-snp", blup, "--bfile", "data", "--out", "out"};
    const std::vector<std::string> dosage_base = {"blup-snp", blup, "--dosage-mach", dose, info, "--out", "out"};

    expect_usage_error("maf nan", extend(base, {"--maf", "nan"}));
    expect_usage_error("maf inf", extend(base, {"--maf", "inf"}));
    expect_usage_error("maf overflow to inf", extend(base, {"--maf", "1e309"}));
    expect_usage_error("maf above range", extend(base, {"--maf", "0.6"}));
    expect_usage_error("maf negative", extend(base, {"--maf", "-0.1"}));
    expect_usage_error("max-maf nan", extend(base, {"--max-maf", "nan"}));
    expect_usage_error("max-maf inf", extend(base, {"--max-maf", "inf"}));
    expect_usage_error("max-maf overflow to inf", extend(base, {"--max-maf", "1e309"}));
    expect_usage_error("max-maf zero", extend(base, {"--max-maf", "0"}));
    expect_usage_error("max-maf negative", extend(base, {"--max-maf", "-0.1"}));
    expect_usage_error("max-maf above half", extend(base, {"--max-maf", "0.6"}));
    expect_usage_error("maf above max-maf", extend(base, {"--maf", "0.4", "--max-maf", "0.2"}));
    expect_usage_error("imput-rsq nan", extend(dosage_base, {"--imput-rsq", "nan"}));
    expect_usage_error("imput-rsq inf", extend(dosage_base, {"--imput-rsq", "inf"}));
    expect_usage_error("imput-rsq above range", extend(dosage_base, {"--imput-rsq", "1.5"}));
    expect_usage_error("imput-rsq negative", extend(dosage_base, {"--imput-rsq", "-0.1"}));
    expect_usage_error("autosome-num zero", extend(base, {"--autosome-num", "0"}));
    expect_usage_error("autosome-num above range", extend(base, {"--autosome-num", "101"}));
    expect_usage_error("chr zero", extend(base, {"--chr", "0"}));
    expect_usage_error("threads zero", extend(base, {"--threads", "0"}));
    expect_usage_error("threads above range", extend(base, {"--threads", "1001"}));
    expect_usage_error("threads not a number", extend(base, {"--threads", "abc"}));

    const cli::BlupSnpParseResult fractional_maf = expect_ok("maf fractional", extend(base, {"--maf", "0.025"}));
    check(fractional_maf.command_.input_.maf_ == 0.025, "maf fractional: value preserved");
    const cli::BlupSnpParseResult boundary_maf = expect_ok("maf boundary", extend(base, {"--maf", "0.5"}));
    check(boundary_maf.command_.input_.maf_ == 0.5, "maf boundary: value preserved");
}

void check_conflicts(const TempFiles& files) {
    const std::string blup = path_text(files.indi_blup_);
    const std::string dose = path_text(files.dose_);
    const std::string info = path_text(files.info_);
    const std::vector<std::string> base = {"blup-snp", blup, "--bfile", "data", "--out", "out"};
    const std::vector<std::string> mach = {"blup-snp", blup, "--dosage-mach", dose, info, "--out", "out"};

    expect_usage_error("both PLINK inputs", {"blup-snp", blup, "--bfile", "data", "--mbfile", "sets.list",
                                             "--out", "out"});
    expect_usage_error("no input", {"blup-snp", blup, "--out", "out"});
    expect_usage_error("bfile with dosage", {"blup-snp", blup, "--bfile", "data", "--dosage-mach", dose, info,
                                             "--out", "out"});
    expect_usage_error("missing out", {"blup-snp", blup, "--bfile", "data"});

    expect_usage_error("bfile with imput-rsq", extend(base, {"--imput-rsq", "0.8"}));
    expect_usage_error("bfile with update-imput-rsq", extend(base, {"--update-imput-rsq", path_text(files.freq_)}));
    expect_usage_error("dosage with chr", extend(mach, {"--chr", "5"}));
    expect_usage_error("dosage with autosome", extend(mach, {"--autosome"}));

    expect_usage_error("update-sex missing file", extend(base, {"--update-sex", "does_not_exist.sex"}));
    expect_usage_error("keep missing file", extend(base, {"--keep", "does_not_exist.keep"}));
    expect_usage_error("unknown option", extend(base, {"--output-format", "gz"}));
}

void check_legacy_rejections(const TempFiles& files) {
    const std::vector<std::string> base = {"blup-snp", path_text(files.indi_blup_), "--bfile", "data", "--out", "out"};

    // The legacy trigger spellings are not registered; every one of them must
    // come back as a usage error instead of silently mapping to a new flag.
    expect_usage_error("alias --blup-snp", extend(base, {"--blup-snp", path_text(files.indi_blup_)}));
    expect_usage_error("alias --reml", extend(base, {"--reml"}));
    expect_usage_error("alias --reml-bivar", extend(base, {"--reml-bivar"}));
    expect_usage_error("alias --cvblup", extend(base, {"--cvblup"}));
}

void check_region_filters(const TempFiles& files) {
    const std::string blup = path_text(files.indi_blup_);
    const std::vector<std::string> base = {"blup-snp", blup, "--bfile", "data", "--out", "out"};
    const cli::BlupSnpParseResult combined = parse(extend(
        base,
        {"--extract-snp", "rs1", "--exclude-region-snp", "rs2", "25", "--extract-region-bp", "2",
         "1000", "25", "--exclude-region-bp", "3", "2000", "25"}));
    if (check(combined.should_run_, "regions combined: " + combined.error_message_)) {
        const cli::RegionFilterOptions& region = combined.command_.region_;
        check(region.extract_snp_ == "rs1", "regions combined: extract-snp");
        check(region.exclude_region_snp_ == "rs2" && region.exclude_region_snp_kb_ == 25,
              "regions combined: exclude-region-snp keeps kb");
        check(region.extract_region_chr_ == 2 && region.extract_region_bp_ == 1000 &&
                  region.extract_region_kb_ == 25,
              "regions combined: extract-region-bp keeps bp and kb");
        check(region.exclude_region_chr_ == 3 && region.exclude_region_bp_ == 2000 &&
                  region.exclude_region_kb_ == 25,
              "regions combined: exclude-region-bp keeps bp and kb");
    }
    const cli::BlupSnpParseResult reverse =
        parse(extend(base, {"--exclude-snp", "rs2", "--extract-region-snp", "rs1", "50"}));
    check(reverse.should_run_ && reverse.command_.region_.exclude_snp_ == "rs2" &&
              reverse.command_.region_.extract_region_snp_ == "rs1" &&
              reverse.command_.region_.extract_region_snp_kb_ == 50,
          "regions reverse: the shared filters parse: " + reverse.error_message_);

    expect_usage_error("regions extract conflict",
                       extend(base, {"--extract-snp", "rs1", "--extract-region-snp", "rs1", "2"}));
    expect_usage_error("regions exclude conflict",
                       extend(base, {"--exclude-snp", "rs1", "--exclude-region-snp", "rs1", "2"}));
    expect_usage_error("regions window zero", extend(base, {"--extract-region-snp", "rs1", "0"}));
    expect_usage_error("regions window high", extend(base, {"--extract-region-snp", "rs1", "100001"}));
    expect_usage_error("regions window not integer", extend(base, {"--extract-region-snp", "rs1", "abc"}));
    expect_usage_error("regions chromosome zero", extend(base, {"--extract-region-bp", "0", "100", "2"}));
    expect_usage_error("regions chromosome high", extend(base, {"--exclude-region-bp", "101", "100", "2"}));
    expect_usage_error("regions window mismatch",
                       extend(base, {"--extract-region-snp", "rs1", "2",
                                     "--exclude-region-bp", "1", "100", "3"}));

    const std::vector<std::string> dosage_base = {
        "blup-snp", blup, "--dosage-mach", path_text(files.dose_), path_text(files.info_), "--out", "out"};
    for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp"}) {
        expect_usage_error("regions dosage " + flag, extend(dosage_base, {flag, "rs1", "2"}));
    }
    for (const std::string& flag : {"--extract-region-bp", "--exclude-region-bp"}) {
        expect_usage_error("regions dosage " + flag, extend(dosage_base, {flag, "1", "100", "2"}));
    }
    const cli::BlupSnpParseResult dosage_snp = parse(extend(dosage_base, {"--extract-snp", "rs1"}));
    check(dosage_snp.should_run_ && dosage_snp.command_.region_.extract_snp_ == "rs1",
          "regions dosage: the single-SNP pair stays available");
}

void check_help() {
    const cli::BlupSnpParseResult help = parse({"blup-snp", "--help"});
    check(!help.should_run_ && help.exit_code_ == 0, "help: exit code 0 expected");
    check(!help.help_text_.empty(), "help: help text expected");
    check(help.error_message_.empty(), "help: error message should be empty");
    for (const std::string name :
         {"indi-blup-file", "--bfile", "--mbfile", "--dosage-mach", "--dosage-mach-gz", "--dosage-beagle",
          "--imput-rsq", "--update-imput-rsq", "--update-sex", "--autosome-num", "--threads", "--out"}) {
        check(help.help_text_.find(name) != std::string::npos, "help: mentions " + name);
    }

    const cli::BlupSnpParseResult short_help = parse({"blup-snp", "-h"});
    check(!short_help.should_run_ && short_help.exit_code_ == 0, "short help: exit code 0 expected");
    check(!short_help.help_text_.empty(), "short help: help text expected");

    // Help short-circuits the required positional, the required --out and the
    // cross-option conflicts.
    const cli::BlupSnpParseResult bare = parse({"blup-snp", "--help"});
    check(!bare.should_run_ && bare.exit_code_ == 0, "bare help: missing options must not matter");
    const cli::BlupSnpParseResult conflict =
        parse({"blup-snp", "does_not_exist.blup", "--max-maf", "0", "--help"});
    check(!conflict.should_run_ && conflict.exit_code_ == 0, "help wins over conflicts: exit code 0 expected");
}

} // namespace

int main() {
    TempFiles files;
    check_defaults(files);
    check_explicit_options(files);
    check_dosage_sources(files);
    check_positional_arguments(files);
    check_non_finite_rejections(files);
    check_conflicts(files);
    check_legacy_rejections(files);
    check_region_filters(files);
    check_help();

    if (failures != 0) {
        std::cerr << failures << " blup-snp CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "blup-snp CLI parser checks passed" << std::endl;
    return 0;
}
