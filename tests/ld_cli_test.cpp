// Parser unit tests for the migration-period `next ld` command tree. The
// tests only exercise cli::parse_ld_command: every usage error must come back
// as exit code 2 without touching the logger, and help must come back as
// exit code 0, both before any data file is read.

#include "cli/LdCli.h"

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

cli::LdParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_ld_command(static_cast<int>(argv.size()), argv.data());
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments);

// The ExistingFile validators need real files; they live in a directory under
// the ctest working directory (unique per build) and are removed when the
// guard goes out of scope.
struct TempFiles {
    std::filesystem::path directory_;
    std::filesystem::path snplist_;
    std::filesystem::path set_list_;
    std::filesystem::path score_file_;
    std::filesystem::path dose_;
    std::filesystem::path info_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;
    std::filesystem::path extract_;
    std::filesystem::path exclude_;
    std::filesystem::path ref_allele_;
    std::filesystem::path freq_;

    TempFiles() : directory_(std::filesystem::path("ld_cli_test_files")) {
        std::filesystem::create_directories(directory_);
        snplist_ = write("snplist.txt", "rs1\nrs2\n");
        set_list_ = write("sets.txt", "ld_cli_test_set1.txt\nld_cli_test_set2.txt\n");
        score_file_ = write("scores.ld", "rs1 1 100 0.2 5 0.1 3 2.5\nrs2 1 200 0.3 6 0.2 4 3.0\n");
        dose_ = write("dose.txt", "rs1 0.1 2\n");
        info_ = write("info.txt", "rs1 0.95 0.1\n");
        keep_ = write("keep.txt", "fam1 ind1\n");
        remove_ = write("remove.txt", "fam1 ind2\n");
        extract_ = write("extract.txt", "rs1\n");
        exclude_ = write("exclude.txt", "rs2\n");
        ref_allele_ = write("ref.txt", "rs1 A G 0.3\n");
        freq_ = write("freq.txt", "rs1 0.3\n");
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

cli::LdParseResult expect_ok(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::LdParseResult result = parse(arguments);
    check(result.should_run_, label + ": parse unexpectedly failed: " + result.error_message_);
    check(result.exit_code_ == 0, label + ": exit code should stay 0 on a run");
    check(result.error_message_.empty(), label + ": error message should be empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
    return result;
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::LdParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

void check_defaults(const TempFiles& files) {
    const cli::LdParseResult blocks =
        expect_ok("blocks defaults", {"ld", "blocks", path_text(files.snplist_), "--bfile", "data", "--out", "out"});
    const cli::LdCommand& b = blocks.command_;
    check(b.action_ == cli::LdAction::Blocks, "blocks defaults: wrong action");
    check(b.snplist_file_ == path_text(files.snplist_), "blocks defaults: snplist positional");
    check(b.window_kb_ == 10000, "blocks defaults: window should be 10000 kb");
    check(b.alpha_ == 0.05, "blocks defaults: alpha should be 0.05");
    check(!b.include_q_, "blocks defaults: include-q should be off");
    check(b.rsq_cutoff_ == 0.0, "blocks defaults: rsq cutoff should be 0");
    check(!b.dominance_ && !b.adjust_, "blocks defaults: dominance and adjust should be off");
    check(b.segment_kb_ == 200, "blocks defaults: segment size should stay at the default");
    check(b.input_source_ == cli::LdInputSource::Bfile, "blocks defaults: bfile source");
    check(b.runtime_.threads_ == 0, "blocks defaults: threads should follow the environment");
    check(b.runtime_.out_ == "out", "blocks defaults: out");
    check(b.input_.autosome_num_ == 22, "blocks defaults: autosome number default");

    const cli::LdParseResult prune =
        expect_ok("prune defaults", {"ld", "prune", "0.5", "--bfile", "data", "--out", "out"});
    const cli::LdCommand& p = prune.command_;
    check(p.action_ == cli::LdAction::Prune, "prune defaults: wrong action");
    check(p.prune_rsq_ == 0.5, "prune defaults: rsq positional");
    check(p.window_kb_ == 10000 && p.alpha_ == 0.05 && p.segment_kb_ == 200,
          "prune defaults: untouched slices keep the defaults");
    check(p.input_source_ == cli::LdInputSource::Bfile, "prune defaults: bfile source");

    const cli::LdParseResult score = expect_ok("score defaults", {"ld", "score", "--bfile", "data", "--out", "out"});
    check(score.command_.action_ == cli::LdAction::Score, "score defaults: wrong action");
    check(score.command_.rsq_cutoff_ == 0.0, "score defaults: rsq cutoff should be 0");
    check(!score.command_.dominance_ && !score.command_.adjust_,
          "score defaults: dominance and adjust should be off");

    const cli::LdParseResult multi = expect_ok(
        "multi defaults", {"ld", "score-multi", path_text(files.set_list_), "--bfile", "data", "--out", "out"});
    check(multi.command_.action_ == cli::LdAction::ScoreMulti, "multi defaults: wrong action");
    check(multi.command_.set_list_file_ == path_text(files.set_list_), "multi defaults: set list positional");
    check(multi.command_.rsq_cutoff_ == 0.0, "multi defaults: rsq cutoff should be 0");

    const cli::LdParseResult region =
        expect_ok("region defaults", {"ld", "score-region", "--bfile", "data", "--out", "out"});
    check(region.command_.action_ == cli::LdAction::ScoreRegion, "region defaults: wrong action");
    check(region.command_.segment_kb_ == 200, "region defaults: omitted size should default to 200 kb");

    const cli::LdParseResult max = expect_ok("max defaults", {"ld", "max-rsq", "--bfile", "data", "--out", "out"});
    check(max.command_.action_ == cli::LdAction::MaxRsq, "max defaults: wrong action");
    check(max.command_.rsq_cutoff_ == 0.0, "max defaults: rsq cutoff should be 0");
    check(max.command_.window_kb_ == 10000, "max defaults: window should be 10000 kb");

    const cli::LdParseResult matrix = expect_ok("matrix defaults", {"ld", "matrix", "--bfile", "data", "--out", "out"});
    const cli::LdCommand& m = matrix.command_;
    check(m.action_ == cli::LdAction::Matrix, "matrix defaults: wrong action");
    check(m.matrix_window_kb_ == 1000, "matrix defaults: window should be 1000 kb");
    check(!m.r_ && !m.r2_, "matrix defaults: r and r2 should be off");
    check(!m.maf_given_ && !m.max_maf_given_, "matrix defaults: maf flags should be unset");
    check(m.input_source_ == cli::LdInputSource::Bfile, "matrix defaults: bfile source");
    check(m.runtime_.threads_ == 0, "matrix defaults: threads should follow the environment");
    check(m.runtime_.out_ == "out", "matrix defaults: out");
    check(m.input_.autosome_num_ == 22, "matrix defaults: autosome number default");
    check(m.window_kb_ == 10000 && m.segment_kb_ == 200, "matrix defaults: untouched slices keep the defaults");
}

void check_blocks_mapping(const TempFiles& files) {
    const cli::LdParseResult result = expect_ok(
        "blocks explicit",
        {"ld", "blocks", path_text(files.snplist_), "--mbfile", "sets.list", "--out", "out",
         "--window-kb", "5000", "--alpha", "0.01", "--include-q", "--threads", "4",
         "--keep", path_text(files.keep_), "--remove", path_text(files.remove_),
         "--extract", path_text(files.extract_), "--exclude", path_text(files.exclude_),
         "--chr", "5", "--autosome", "--maf", "0.05", "--max-maf", "0.4",
         "--update-ref-allele", path_text(files.ref_allele_), "--update-freq", path_text(files.freq_),
         "--autosome-num", "30"});
    const cli::LdCommand& command = result.command_;
    check(command.window_kb_ == 5000, "blocks explicit: window");
    check(command.alpha_ == 0.01, "blocks explicit: alpha");
    check(command.include_q_, "blocks explicit: include-q");
    check(command.input_source_ == cli::LdInputSource::Mbfile, "blocks explicit: mbfile source");
    check(command.input_.mbfile_ == "sets.list", "blocks explicit: mbfile");
    check(command.input_.keep_file_ == path_text(files.keep_), "blocks explicit: keep");
    check(command.input_.remove_file_ == path_text(files.remove_), "blocks explicit: remove");
    check(command.input_.extract_file_ == path_text(files.extract_), "blocks explicit: extract");
    check(command.input_.exclude_file_ == path_text(files.exclude_), "blocks explicit: exclude");
    check(command.input_.chr_ == 5 && command.input_.autosome_, "blocks explicit: chromosome filters");
    check(command.input_.maf_ == 0.05 && command.input_.max_maf_ == 0.4, "blocks explicit: maf filters");
    check(command.input_.update_ref_allele_file_ == path_text(files.ref_allele_),
          "blocks explicit: update-ref-allele");
    check(command.input_.update_freq_file_ == path_text(files.freq_), "blocks explicit: update-freq");
    check(command.input_.autosome_num_ == 30, "blocks explicit: autosome number");
    check(command.maf_given_ && command.max_maf_given_, "blocks explicit: maf filters marked given");
    check(command.runtime_.threads_ == 4, "blocks explicit: threads");
}

void check_dosage_sources(const TempFiles& files) {
    const std::string dose = path_text(files.dose_);
    const std::string info = path_text(files.info_);

    const cli::LdParseResult mach = expect_ok(
        "mach source", {"ld", "prune", "0.9999", "--dosage-mach", dose, info, "--out", "out",
                        "--imput-rsq", "0.4", "--window-kb", "20000"});
    check(mach.command_.input_source_ == cli::LdInputSource::DosageMach, "mach source: typed source");
    check(mach.command_.prune_rsq_ == 0.9999, "mach source: rsq boundary");
    check(mach.command_.dosage_.format_ == cli::DosageFormat::Mach, "mach source: format");
    check(mach.command_.dosage_.dose_file_ == dose && mach.command_.dosage_.info_file_ == info,
          "mach source: dosage files");
    check(mach.command_.dosage_.imput_rsq_ == 0.4, "mach source: imput-rsq");
    check(mach.command_.window_kb_ == 20000, "mach source: window boundary");

    const cli::LdParseResult mach_gz = expect_ok(
        "mach-gz source", {"ld", "score", "--dosage-mach-gz", dose, info, "--out", "out",
                           "--rsq-cutoff", "1", "--adjust", "--window-kb", "1"});
    check(mach_gz.command_.input_source_ == cli::LdInputSource::DosageMachGz, "mach-gz source: typed source");
    check(mach_gz.command_.dosage_.format_ == cli::DosageFormat::MachGz, "mach-gz source: format");
    check(mach_gz.command_.rsq_cutoff_ == 1.0, "mach-gz source: rsq boundary");
    check(mach_gz.command_.adjust_ && !mach_gz.command_.dominance_, "mach-gz source: adjust without dominance");
    check(mach_gz.command_.window_kb_ == 1, "mach-gz source: window boundary");

    const cli::LdParseResult beagle = expect_ok(
        "beagle source", {"ld", "score-multi", path_text(files.set_list_), "--dosage-beagle", dose, info,
                          "--out", "out", "--rsq-cutoff", "0.5", "--adjust"});
    check(beagle.command_.input_source_ == cli::LdInputSource::DosageBeagle, "beagle source: typed source");
    check(beagle.command_.dosage_.format_ == cli::DosageFormat::Beagle, "beagle source: format");
    check(beagle.command_.rsq_cutoff_ == 0.5, "beagle source: rsq cutoff");
    check(beagle.command_.adjust_, "beagle source: adjust");

    const cli::LdParseResult max_bfile =
        expect_ok("max bfile", {"ld", "max-rsq", "--mbfile", "sets.list", "--out", "out",
                                "--rsq-cutoff", "0.99", "--adjust", "--dominance"});
    check(max_bfile.command_.input_source_ == cli::LdInputSource::Mbfile, "max bfile: typed source");
    check(max_bfile.command_.rsq_cutoff_ == 0.99, "max bfile: rsq cutoff");
    check(max_bfile.command_.adjust_ && max_bfile.command_.dominance_, "max bfile: adjust and dominance");

    const cli::LdParseResult region_bfile = expect_ok(
        "region bfile", {"ld", "score-region", "50", "--bfile", "data", "--out", "out",
                         "--rsq-cutoff", "0.9", "--adjust", "--dominance", "--window-kb", "20000"});
    check(region_bfile.command_.action_ == cli::LdAction::ScoreRegion, "region bfile: action");
    check(region_bfile.command_.segment_kb_ == 50, "region bfile: size positional");
    check(region_bfile.command_.input_source_ == cli::LdInputSource::Bfile, "region bfile: typed source");
    check(region_bfile.command_.rsq_cutoff_ == 0.9, "region bfile: rsq cutoff");
    check(region_bfile.command_.adjust_ && region_bfile.command_.dominance_, "region bfile: adjust and dominance");

    const cli::LdParseResult region_score = expect_ok(
        "region score file", {"ld", "score-region", "--score-file", path_text(files.score_file_), "--out", "out",
                              "--dominance", "--threads", "2"});
    check(region_score.command_.input_source_ == cli::LdInputSource::ScoreFile,
          "region score file: typed source");
    check(region_score.command_.score_file_ == path_text(files.score_file_), "region score file: score file");
    check(region_score.command_.segment_kb_ == 200, "region score file: omitted size keeps 200 kb");
    check(region_score.command_.dominance_, "region score file: dominance stays valid with --score-file");
    check(region_score.command_.runtime_.threads_ == 2, "region score file: threads");
}

void check_positional_arguments(const TempFiles& files) {
    const std::string snplist = path_text(files.snplist_);

    expect_usage_error("blocks without snplist", {"ld", "blocks", "--bfile", "data", "--out", "out"});
    expect_usage_error("blocks extra positional",
                       {"ld", "blocks", snplist, "junk", "--bfile", "data", "--out", "out"});
    expect_usage_error("blocks missing snplist file",
                       {"ld", "blocks", "does_not_exist.txt", "--bfile", "data", "--out", "out"});

    expect_usage_error("prune without rsq", {"ld", "prune", "--bfile", "data", "--out", "out"});
    expect_usage_error("prune rsq not a number", {"ld", "prune", "abc", "--bfile", "data", "--out", "out"});
    expect_usage_error("prune rsq nan", {"ld", "prune", "nan", "--bfile", "data", "--out", "out"});
    expect_usage_error("prune rsq below range", {"ld", "prune", "0.00005", "--bfile", "data", "--out", "out"});
    expect_usage_error("prune rsq above range", {"ld", "prune", "0.99991", "--bfile", "data", "--out", "out"});
    expect_usage_error("prune rsq negative", {"ld", "prune", "-0.5", "--bfile", "data", "--out", "out"});
    expect_usage_error("prune extra positional",
                       {"ld", "prune", "0.5", "junk", "--bfile", "data", "--out", "out"});
    expect_ok("prune rsq lower boundary", {"ld", "prune", "0.0001", "--bfile", "data", "--out", "out"});
    expect_ok("prune rsq upper boundary", {"ld", "prune", "0.9999", "--bfile", "data", "--out", "out"});

    expect_usage_error("score rejects positional", {"ld", "score", "junk", "--bfile", "data", "--out", "out"});
    expect_usage_error("max rejects positional",
                       {"ld", "max-rsq", "junk", "--bfile", "data", "--out", "out"});

    expect_ok("region size lower boundary",
              {"ld", "score-region", "10", "--bfile", "data", "--out", "out"});
    expect_usage_error("region size below minimum",
                       {"ld", "score-region", "9", "--bfile", "data", "--out", "out"});
    expect_usage_error("region size not a number",
                       {"ld", "score-region", "abc", "--bfile", "data", "--out", "out"});
    expect_usage_error("region extra positional",
                       {"ld", "score-region", "50", "junk", "--bfile", "data", "--out", "out"});

    expect_ok("multi setlist before options",
              {"ld", "score-multi", path_text(files.set_list_), "--mbfile", "sets.list", "--out", "out"});
}

void check_alias_rejections(const TempFiles& files) {
    const std::string snplist = path_text(files.snplist_);
    const std::string set_list = path_text(files.set_list_);
    const std::vector<std::string> blocks_base = {"ld", "blocks", snplist, "--bfile", "data", "--out", "out"};
    const std::vector<std::string> prune_base = {"ld", "prune", "0.5", "--bfile", "data", "--out", "out"};
    const std::vector<std::string> score_base = {"ld", "score", "--bfile", "data", "--out", "out"};
    const std::vector<std::string> multi_base = {"ld", "score-multi", set_list, "--bfile", "data", "--out", "out"};
    const std::vector<std::string> region_base = {"ld", "score-region", "--bfile", "data", "--out", "out"};
    const std::vector<std::string> max_base = {"ld", "max-rsq", "--bfile", "data", "--out", "out"};

    // The legacy trigger spellings are not registered; every one of them must
    // come back as a usage error instead of silently mapping to a new flag.
    expect_usage_error("alias --ld", extend(blocks_base, {"--ld", snplist}));
    expect_usage_error("alias --ld-sig", extend(blocks_base, {"--ld-sig", "0.1"}));
    expect_usage_error("alias --ld-i", extend(blocks_base, {"--ld-i"}));
    expect_usage_error("alias --ld-pruning", extend(prune_base, {"--ld-pruning", "0.5"}));
    expect_usage_error("alias --ld-pruning-wind", extend(prune_base, {"--ld-pruning-wind", "100"}));
    expect_usage_error("alias --ld-score", extend(score_base, {"--ld-score"}));
    expect_usage_error("alias --ld-score-adj", extend(score_base, {"--ld-score-adj"}));
    expect_usage_error("alias --ld-score-multi", extend(score_base, {"--ld-score-multi", set_list}));
    expect_usage_error("alias --ld-score-region", extend(region_base, {"--ld-score-region", "100"}));
    expect_usage_error("alias --ld-max-rsq", extend(max_base, {"--ld-max-rsq"}));
    expect_usage_error("alias --ld-file", extend(region_base, {"--ld-file", path_text(files.score_file_)}));
    expect_usage_error("alias --ld-rsq-cutoff", extend(score_base, {"--ld-rsq-cutoff", "0.5"}));
    // The K15 step spelling never becomes a new flag either.
    expect_usage_error("alias --ld-step", extend(blocks_base, {"--ld-step", "5"}));
    expect_usage_error("alias --ld-wind-kb", extend(blocks_base, {"--ld-wind-kb", "100"}));
    expect_usage_error("alias --ld-wind", extend(blocks_base, {"--ld-wind", "100"}));
}

void check_non_finite_rejections(const TempFiles& files) {
    const std::string dose = path_text(files.dose_);
    const std::string info = path_text(files.info_);
    const std::vector<std::string> blocks_base = {"ld", "blocks", path_text(files.snplist_), "--bfile", "data",
                                                  "--out", "out"};
    const std::vector<std::string> score_base = {"ld", "score", "--bfile", "data", "--out", "out"};
    const std::vector<std::string> prune_base = {"ld", "prune", "0.5", "--dosage-mach", dose, info, "--out", "out"};

    expect_usage_error("maf nan", extend(score_base, {"--maf", "nan"}));
    expect_usage_error("maf inf", extend(score_base, {"--maf", "inf"}));
    expect_usage_error("max-maf nan", extend(score_base, {"--max-maf", "nan"}));
    expect_usage_error("max-maf inf", extend(score_base, {"--max-maf", "inf"}));
    expect_usage_error("max-maf zero", extend(score_base, {"--max-maf", "0"}));
    expect_usage_error("max-maf negative", extend(score_base, {"--max-maf", "-0.1"}));
    expect_usage_error("max-maf above half", extend(score_base, {"--max-maf", "0.6"}));
    expect_usage_error("maf above max-maf",
                       extend(score_base, {"--maf", "0.4", "--max-maf", "0.2"}));
    expect_usage_error("imput-rsq nan", extend(prune_base, {"--imput-rsq", "nan"}));
    expect_usage_error("imput-rsq inf", extend(prune_base, {"--imput-rsq", "inf"}));
    expect_usage_error("alpha nan", extend(blocks_base, {"--alpha", "nan"}));
    expect_usage_error("alpha inf", extend(blocks_base, {"--alpha", "inf"}));
    expect_usage_error("alpha zero", extend(blocks_base, {"--alpha", "0"}));
    expect_usage_error("alpha negative", extend(blocks_base, {"--alpha", "-0.05"}));
    expect_usage_error("alpha overflow to inf", extend(blocks_base, {"--alpha", "1e309"}));
    expect_usage_error("rsq-cutoff nan", extend(score_base, {"--rsq-cutoff", "nan"}));
    expect_usage_error("rsq-cutoff inf", extend(score_base, {"--rsq-cutoff", "inf"}));
    expect_usage_error("rsq-cutoff above range", extend(score_base, {"--rsq-cutoff", "1.5"}));
    expect_usage_error("rsq-cutoff negative", extend(score_base, {"--rsq-cutoff", "-0.5"}));
    expect_usage_error("window-kb zero", extend(score_base, {"--window-kb", "0"}));
    expect_usage_error("window-kb above range", extend(score_base, {"--window-kb", "20001"}));
    expect_usage_error("window-kb not a number", extend(score_base, {"--window-kb", "nan"}));
    const cli::LdParseResult fractional_window = expect_ok(
        "window-kb fractional", extend(score_base, {"--window-kb", "10.5"}));
    check(fractional_window.command_.window_kb_ == 10.5, "window-kb preserves real values");
}

void check_matrix(const TempFiles& files) {
    const std::string dose = path_text(files.dose_);
    const std::string info = path_text(files.info_);
    const std::vector<std::string> matrix_base = {"ld", "matrix", "--bfile", "data", "--out", "out"};

    const cli::LdParseResult explicit_r2 =
        expect_ok("matrix explicit", {"ld", "matrix", "--mbfile", "sets.list", "--out", "out",
                                      "--window-kb", "0", "--r2", "--threads", "3",
                                      "--maf", "0", "--autosome-num", "25"});
    const cli::LdCommand& command = explicit_r2.command_;
    check(command.action_ == cli::LdAction::Matrix, "matrix explicit: wrong action");
    check(command.matrix_window_kb_ == 0, "matrix explicit: window 0 selects the whole chromosome");
    check(command.r2_ && !command.r_, "matrix explicit: r2 flag");
    check(command.input_source_ == cli::LdInputSource::Mbfile, "matrix explicit: mbfile source");
    check(command.input_.mbfile_ == "sets.list", "matrix explicit: mbfile");
    check(command.runtime_.threads_ == 3, "matrix explicit: threads");
    check(command.input_.autosome_num_ == 25, "matrix explicit: autosome number");
    check(command.maf_given_ && command.input_.maf_ == 0.0, "matrix explicit: explicit --maf 0 marks the filter given");
    check(!command.max_maf_given_, "matrix explicit: max-maf stays unset");

    const cli::LdParseResult explicit_r =
        expect_ok("matrix explicit r", extend(matrix_base, {"--r", "--window-kb", "2147483"}));
    check(explicit_r.command_.r_ && !explicit_r.command_.r2_, "matrix explicit r: r flag");
    check(explicit_r.command_.matrix_window_kb_ == 2147483, "matrix explicit r: window upper boundary");

    const cli::LdParseResult max_maf = expect_ok("matrix max-maf given", extend(matrix_base, {"--max-maf", "0.4"}));
    check(max_maf.command_.max_maf_given_ && !max_maf.command_.maf_given_, "matrix max-maf given: typed flags");
    check(max_maf.command_.input_.max_maf_ == 0.4, "matrix max-maf given: value");

    const cli::LdParseResult cuda_matrix =
        expect_ok("matrix cuda device", extend(matrix_base, {"--device", "cuda", "--gpu-id", "1"}));
    check(cuda_matrix.command_.device_ == "cuda" && cuda_matrix.command_.gpu_id_ == 1,
          "matrix cuda device: records device and gpu_id");
    const cli::LdParseResult metal_matrix =
        expect_ok("matrix metal device", extend(matrix_base, {"--device", "metal", "--gpu-id", "0"}));
    check(metal_matrix.command_.device_ == "metal" && metal_matrix.command_.gpu_id_ == 0,
          "matrix metal device: records device and gpu_id");
    expect_usage_error("matrix unknown device", extend(matrix_base, {"--device", "tpu"}));
    expect_usage_error("matrix gpu-id without cuda", extend(matrix_base, {"--gpu-id", "0"}));
    expect_usage_error("matrix negative gpu-id", extend(matrix_base, {"--device", "cuda", "--gpu-id", "-1"}));

    const cli::LdParseResult cuda_score =
        expect_ok("score cuda device", {"ld", "score", "--bfile", "data", "--out", "out", "--device", "cuda", "--gpu-id", "2"});
    check(cuda_score.command_.action_ == cli::LdAction::Score && cuda_score.command_.device_ == "cuda" &&
              cuda_score.command_.gpu_id_ == 2,
          "score cuda device: records device and gpu_id");
    const cli::LdParseResult metal_score = expect_ok(
        "score metal device", {"ld", "score", "--bfile", "data", "--out", "out", "--device", "metal", "--gpu-id", "0"});
    check(metal_score.command_.action_ == cli::LdAction::Score && metal_score.command_.device_ == "metal" &&
              metal_score.command_.gpu_id_ == 0,
          "score metal device: records device and gpu_id");
    expect_usage_error("score gpu-id without cuda", {"ld", "score", "--bfile", "data", "--out", "out", "--gpu-id", "0"});

    const cli::LdParseResult cuda_prune = expect_ok(
        "prune cuda device", {"ld", "prune", "0.5", "--bfile", "data", "--out", "out", "--device", "cuda", "--gpu-id", "1"});
    check(cuda_prune.command_.action_ == cli::LdAction::Prune && cuda_prune.command_.device_ == "cuda" &&
              cuda_prune.command_.gpu_id_ == 1,
          "prune cuda device: records device and gpu_id");
    const cli::LdParseResult metal_prune = expect_ok(
        "prune metal device",
        {"ld", "prune", "0.5", "--bfile", "data", "--out", "out", "--device", "metal", "--gpu-id", "0"});
    check(metal_prune.command_.action_ == cli::LdAction::Prune && metal_prune.command_.device_ == "metal" &&
              metal_prune.command_.gpu_id_ == 0,
          "prune metal device: records device and gpu_id");
    expect_usage_error("prune gpu-id without cuda",
                       {"ld", "prune", "0.5", "--bfile", "data", "--out", "out", "--gpu-id", "0"});

    expect_usage_error("matrix r and r2", extend(matrix_base, {"--r", "--r2"}));
    expect_usage_error("matrix window negative", extend(matrix_base, {"--window-kb", "-1"}));
    expect_usage_error("matrix window above ceiling", extend(matrix_base, {"--window-kb", "2147484"}));
    expect_usage_error("matrix window not a number", extend(matrix_base, {"--window-kb", "abc"}));
    expect_usage_error("matrix window noninteger", extend(matrix_base, {"--window-kb", "10.5"}));
    expect_usage_error("matrix window nan", extend(matrix_base, {"--window-kb", "nan"}));
    expect_usage_error("matrix window inf", extend(matrix_base, {"--window-kb", "inf"}));
    expect_usage_error("matrix both inputs", extend(matrix_base, {"--mbfile", "sets.list"}));
    expect_usage_error("matrix no input", {"ld", "matrix", "--out", "out"});
    expect_usage_error("matrix dosage input", {"ld", "matrix", "--dosage-mach", dose, info, "--out", "out"});
    expect_usage_error("matrix extra positional", extend(matrix_base, {"junk"}));
    expect_usage_error("matrix missing out", {"ld", "matrix", "--bfile", "data"});
    expect_usage_error("matrix maf nan", extend(matrix_base, {"--maf", "nan"}));
    expect_usage_error("matrix max-maf inf", extend(matrix_base, {"--max-maf", "inf"}));

    // Options of the six LDWorkflow actions are unknown on matrix.
    expect_usage_error("matrix rejects alpha", extend(matrix_base, {"--alpha", "0.1"}));
    expect_usage_error("matrix rejects rsq-cutoff", extend(matrix_base, {"--rsq-cutoff", "0.1"}));
    expect_usage_error("matrix rejects adjust", extend(matrix_base, {"--adjust"}));
    expect_usage_error("matrix rejects dominance", extend(matrix_base, {"--dominance"}));
    expect_usage_error("matrix rejects score-file",
                       extend(matrix_base, {"--score-file", path_text(files.score_file_)}));

    // The legacy trigger and window spellings stay rejected.
    expect_usage_error("matrix legacy --ld-matrix", extend(matrix_base, {"--ld-matrix"}));
    expect_usage_error("matrix legacy --ld-wind", extend(matrix_base, {"--ld-wind", "100"}));
}

void check_conflicts(const TempFiles& files) {
    const std::string dose = path_text(files.dose_);
    const std::string info = path_text(files.info_);
    const std::string score_path = path_text(files.score_file_);
    const std::vector<std::string> score_mach = {"ld", "score", "--dosage-mach", dose, info, "--out", "out"};
    const std::vector<std::string> prune_mach = {"ld", "prune", "0.5", "--dosage-mach", dose, info, "--out", "out"};
    const std::vector<std::string> region_score =
        {"ld", "score-region", "--score-file", score_path, "--out", "out"};

    expect_usage_error("bfile with imput-rsq",
                       {"ld", "score", "--bfile", "data", "--out", "out", "--imput-rsq", "0.8"});
    expect_usage_error("bfile with update-imput-rsq",
                       {"ld", "score", "--bfile", "data", "--out", "out", "--update-imput-rsq",
                        path_text(files.freq_)});
    expect_usage_error("dosage with dominance", extend(score_mach, {"--dominance"}));
    expect_usage_error("dosage with chr", extend(score_mach, {"--chr", "5"}));
    expect_usage_error("dosage with autosome", extend(score_mach, {"--autosome"}));
    expect_usage_error("prune dosage with chr", extend(prune_mach, {"--chr", "5"}));
    expect_usage_error("prune dosage with autosome", extend(prune_mach, {"--autosome"}));

    expect_usage_error("score file with window", extend(region_score, {"--window-kb", "5000"}));
    expect_usage_error("score file with rsq cutoff", extend(region_score, {"--rsq-cutoff", "0.5"}));
    expect_usage_error("score file with adjust", extend(region_score, {"--adjust"}));
    expect_usage_error("score file with keep", extend(region_score, {"--keep", path_text(files.keep_)}));
    expect_usage_error("score file with remove", extend(region_score, {"--remove", path_text(files.remove_)}));
    expect_usage_error("score file with extract", extend(region_score, {"--extract", path_text(files.extract_)}));
    expect_usage_error("score file with exclude", extend(region_score, {"--exclude", path_text(files.exclude_)}));
    expect_usage_error("score file with chr", extend(region_score, {"--chr", "5"}));
    expect_usage_error("score file with autosome", extend(region_score, {"--autosome"}));
    expect_usage_error("score file with maf", extend(region_score, {"--maf", "0.05"}));
    expect_usage_error("score file with max-maf", extend(region_score, {"--max-maf", "0.4"}));
    expect_usage_error("score file with update-ref-allele",
                       extend(region_score, {"--update-ref-allele", path_text(files.ref_allele_)}));
    expect_usage_error("score file with update-freq",
                       extend(region_score, {"--update-freq", path_text(files.freq_)}));
    expect_usage_error("score file missing file",
                       {"ld", "score-region", "--score-file", "does_not_exist.ld", "--out", "out"});

    expect_usage_error("blocks with dosage",
                       {"ld", "blocks", path_text(files.snplist_), "--dosage-mach", dose, info, "--out", "out"});
    expect_usage_error("region with dosage",
                       {"ld", "score-region", "--dosage-beagle", dose, info, "--out", "out"});

    expect_usage_error("blocks both inputs",
                       {"ld", "blocks", path_text(files.snplist_), "--bfile", "data", "--mbfile", "sets.list",
                        "--out", "out"});
    expect_usage_error("blocks no input", {"ld", "blocks", path_text(files.snplist_), "--out", "out"});
    expect_usage_error("score two inputs",
                       {"ld", "score", "--bfile", "data", "--dosage-mach", dose, info, "--out", "out"});
    expect_usage_error("score no input", {"ld", "score", "--out", "out"});
    expect_usage_error("region bfile and score file",
                       {"ld", "score-region", "--bfile", "data", "--score-file", score_path, "--out", "out"});
    expect_usage_error("region no input", {"ld", "score-region", "--out", "out"});
    expect_usage_error("missing out", {"ld", "score", "--bfile", "data"});
    expect_usage_error("no action", {"ld", "--bfile", "data", "--out", "out"});
    expect_usage_error("unknown action", {"ld", "wind", "--bfile", "data", "--out", "out"});
    expect_usage_error("bare ld", {"ld"});
    expect_usage_error("multiple actions",
                       {"ld", "score", "prune", "0.5", "--bfile", "data", "--out", "out"});

    // --dominance stays the one allowed extra under --score-file: the segment
    // writer only picks the dominance output suffix from it.
    expect_ok("score file with dominance",
              {"ld", "score-region", "--score-file", score_path, "--out", "out", "--dominance"});
    expect_usage_error("score file with autosome-num", extend(region_score, {"--autosome-num", "30"}));
    expect_ok("score file with threads",
              {"ld", "score-region", "--score-file", score_path, "--out", "out", "--threads", "8"});
}

void check_region_filters(const TempFiles& files) {
    const std::string dose = path_text(files.dose_);
    const std::string info = path_text(files.info_);
    const std::string score_path = path_text(files.score_file_);

    const cli::LdParseResult score = expect_ok(
        "regions score",
        {"ld", "score", "--bfile", "data", "--out", "out", "--extract-snp", "rs1",
         "--exclude-region-snp", "rs2", "25", "--extract-region-bp", "2", "1000", "25",
         "--exclude-region-bp", "3", "2000", "25"});
    const cli::RegionFilterOptions& region = score.command_.region_;
    check(region.extract_snp_ == "rs1", "regions score: extract-snp");
    check(region.exclude_region_snp_ == "rs2" && region.exclude_region_snp_kb_ == 25,
          "regions score: exclude-region-snp keeps kb");
    check(region.extract_region_chr_ == 2 && region.extract_region_bp_ == 1000 &&
              region.extract_region_kb_ == 25,
          "regions score: extract-region-bp keeps bp and kb");
    check(region.exclude_region_chr_ == 3 && region.exclude_region_bp_ == 2000 &&
              region.exclude_region_kb_ == 25,
          "regions score: exclude-region-bp keeps bp and kb");

    for (const std::vector<std::string>& arguments : std::vector<std::vector<std::string>>{
             {"ld", "blocks", path_text(files.snplist_), "--bfile", "data", "--out", "out",
              "--exclude-snp", "rs2"},
             {"ld", "prune", "0.5", "--bfile", "data", "--out", "out", "--extract-region-snp", "rs1", "50"},
             {"ld", "score", "--bfile", "data", "--out", "out", "--extract-region-bp", "1", "100", "2"},
             {"ld", "score-multi", path_text(files.set_list_), "--bfile", "data", "--out", "out",
              "--exclude-region-bp", "1", "100", "2"},
             {"ld", "score-region", "--bfile", "data", "--out", "out", "--extract-snp", "rs1"},
             {"ld", "max-rsq", "--bfile", "data", "--out", "out", "--exclude-snp", "rs2"}}) {
        const cli::LdParseResult result = parse(arguments);
        check(result.should_run_, "regions action: parse failed: " + result.error_message_);
    }

    expect_usage_error("regions extract conflict",
                       {"ld", "score", "--bfile", "data", "--out", "out", "--extract-snp", "rs1",
                        "--extract-region-snp", "rs1", "2"});
    expect_usage_error("regions exclude conflict",
                       {"ld", "score", "--bfile", "data", "--out", "out", "--exclude-snp", "rs1",
                        "--exclude-region-snp", "rs1", "2"});
    expect_usage_error("regions window zero",
                       {"ld", "score", "--bfile", "data", "--out", "out", "--extract-region-snp", "rs1", "0"});
    expect_usage_error("regions window high",
                       {"ld", "score", "--bfile", "data", "--out", "out", "--extract-region-snp", "rs1", "100001"});
    expect_usage_error("regions window not integer",
                       {"ld", "score", "--bfile", "data", "--out", "out", "--extract-region-snp", "rs1", "abc"});
    expect_usage_error("regions chromosome zero",
                       {"ld", "score", "--bfile", "data", "--out", "out", "--extract-region-bp", "0", "100", "2"});
    expect_usage_error("regions chromosome high",
                       {"ld", "max-rsq", "--bfile", "data", "--out", "out", "--exclude-region-bp", "101", "100", "2"});
    expect_usage_error("regions window mismatch",
                       {"ld", "score", "--bfile", "data", "--out", "out", "--extract-region-snp", "rs1", "2",
                        "--exclude-region-bp", "1", "100", "3"});

    // The dosage reader applies the single-SNP pair only.
    for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp"}) {
        expect_usage_error("regions dosage " + flag,
                           {"ld", "score", "--dosage-mach", dose, info, "--out", "out", flag, "rs1", "2"});
    }
    for (const std::string& flag : {"--extract-region-bp", "--exclude-region-bp"}) {
        expect_usage_error("regions dosage " + flag,
                           {"ld", "score", "--dosage-mach", dose, info, "--out", "out", flag, "1", "100", "2"});
    }
    const cli::LdParseResult dosage_snp = expect_ok(
        "regions dosage single", {"ld", "score", "--dosage-mach", dose, info, "--out", "out",
                                  "--extract-snp", "rs1"});
    check(dosage_snp.command_.region_.extract_snp_ == "rs1",
          "regions dosage: the single-SNP pair stays available");

    // matrix does not register the shared region slice.
    for (const std::vector<std::string>& arguments : std::vector<std::vector<std::string>>{
             {"ld", "matrix", "--bfile", "data", "--out", "out", "--extract-snp", "rs1"},
             {"ld", "matrix", "--bfile", "data", "--out", "out", "--exclude-region-bp", "1", "100", "2"}}) {
        expect_usage_error("regions matrix", arguments);
    }
    // --score-file reads no genotypes, so every region filter is a usage error.
    expect_usage_error("regions score file",
                       {"ld", "score-region", "--score-file", score_path, "--out", "out",
                        "--extract-snp", "rs1"});
    expect_usage_error("regions score file region",
                       {"ld", "score-region", "--score-file", score_path, "--out", "out",
                        "--exclude-region-bp", "1", "100", "2"});
}

void check_help() {
    const cli::LdParseResult root = parse({"ld", "--help"});
    check(!root.should_run_ && root.exit_code_ == 0, "root help: exit code 0 expected");
    check(!root.help_text_.empty(), "root help: help text expected");
    for (const std::string action : {"blocks", "prune", "score-multi", "score-region", "max-rsq", "matrix"}) {
        check(root.help_text_.find(action) != std::string::npos, "root help: mentions " + action);
    }

    const cli::LdParseResult blocks = parse({"ld", "blocks", "--help"});
    check(!blocks.should_run_ && blocks.exit_code_ == 0, "blocks help: exit code 0 expected");
    check(blocks.help_text_.find("--alpha") != std::string::npos, "blocks help: lists --alpha");
    check(blocks.help_text_.find("--include-q") != std::string::npos, "blocks help: lists --include-q");
    check(blocks.help_text_.find("--window-kb") != std::string::npos, "blocks help: lists --window-kb");

    const cli::LdParseResult prune = parse({"ld", "prune", "-h"});
    check(!prune.should_run_ && prune.exit_code_ == 0, "prune -h: exit code 0 expected");
    check(prune.help_text_.find("rsq") != std::string::npos, "prune help: mentions the rsq positional");

    const cli::LdParseResult score = parse({"ld", "score", "--help"});
    check(!score.should_run_ && score.exit_code_ == 0, "score help: exit code 0 expected");
    check(score.help_text_.find("--rsq-cutoff") != std::string::npos, "score help: lists --rsq-cutoff");
    check(score.help_text_.find("--dosage-mach") != std::string::npos, "score help: lists --dosage-mach");

    const cli::LdParseResult region = parse({"ld", "score-region", "--help"});
    check(!region.should_run_ && region.exit_code_ == 0, "region help: exit code 0 expected");
    check(region.help_text_.find("--score-file") != std::string::npos, "region help: lists --score-file");

    const cli::LdParseResult matrix = parse({"ld", "matrix", "--help"});
    check(!matrix.should_run_ && matrix.exit_code_ == 0, "matrix help: exit code 0 expected");
    check(matrix.help_text_.find("--window-kb") != std::string::npos, "matrix help: lists --window-kb");
    check(matrix.help_text_.find("--r2") != std::string::npos, "matrix help: lists --r2");
    check(matrix.help_text_.find("--bfile") != std::string::npos, "matrix help: lists --bfile");

    // Help short-circuits the required options, the input rule and the
    // cross-option conflicts.
    const cli::LdParseResult bare = parse({"ld", "score", "--help"});
    check(!bare.should_run_ && bare.exit_code_ == 0, "score help: missing --out must not matter");
    const cli::LdParseResult conflict = parse({"ld", "blocks", "missing.txt", "--alpha", "0", "--help"});
    check(!conflict.should_run_ && conflict.exit_code_ == 0,
          "blocks help wins over conflicts: exit code 0 expected");
}

} // namespace

int main() {
    TempFiles files;
    check_defaults(files);
    check_blocks_mapping(files);
    check_dosage_sources(files);
    check_positional_arguments(files);
    check_alias_rejections(files);
    check_non_finite_rejections(files);
    check_matrix(files);
    check_conflicts(files);
    check_region_filters(files);
    check_help();

    if (failures != 0) {
        std::cerr << failures << " ld CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "ld CLI parser checks passed" << std::endl;
    return 0;
}
