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
    std::filesystem::path dose_;
    std::filesystem::path info_;
    std::filesystem::path rsq_;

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
        dose_ = write("dose.txt", "F1:I1 DOSE 0.0 1.0\n");
        info_ = write("info.txt", "SNP A1 A2 0 0 0 Rsq\nrs1 A G 0 0 0 0.9\n");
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
    check(!command.use_v2_module_ && command.num_parts_ == 1 && command.part_ == 1,
          "build defaults: v2 partition mode should be off");
    check(!command.sparse_output_ && command.sparse_cutoff_ == 0.05,
          "build defaults: sparse output should be off with its default cutoff ready");
    check(command.geno_rate_ == 1.0 && command.xchr_dosage_compensation_ == -1,
          "build defaults: v2 genotype and X-dosage settings");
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

void check_v2_construction(const TempFiles& files) {
    const cli::GrmParseResult part = parse(extend(base_arguments(), {"--part", "12", "1"}));
    check(part.should_run_ && part.command_.use_v2_module_ && part.command_.num_parts_ == 12 &&
              part.command_.part_ == 1 && part.command_.runtime_.out_ == "out.part_12_01" &&
              !part.command_.sparse_output_,
          "partition maps its typed geometry and pre-log suffix: " + part.error_message_);

    const cli::GrmParseResult minimal = parse(extend(base_arguments(), {"--part", "1", "1"}));
    check(minimal.should_run_ && minimal.command_.runtime_.out_ == "out.part_1_1",
          "the minimal one-part geometry parses: " + minimal.error_message_);

    const cli::GrmParseResult dominance_sparse = parse(extend(
        base_arguments(),
        {"--part", "2", "2", "--dominance", "--algorithm", "1", "--sparse-cutoff",
         "--geno", "0.8", "--autosome-num", "22", "--threads", "4"}));
    check(dominance_sparse.should_run_, "dominance sparse partition parses: " + dominance_sparse.error_message_);
    check(dominance_sparse.command_.use_v2_module_ && dominance_sparse.command_.dominance_ &&
              dominance_sparse.command_.algorithm_ == 1,
          "dominance sparse partition selects v2 and its algorithm");
    check(dominance_sparse.command_.sparse_output_ && dominance_sparse.command_.sparse_cutoff_ == 0.05,
          "dominance sparse partition keeps the no-value cutoff default");
    check(dominance_sparse.command_.geno_rate_ == 0.8 && dominance_sparse.command_.runtime_.threads_ == 4,
          "dominance sparse partition maps genotype rate and threads");
    check(dominance_sparse.command_.runtime_.out_ == "out.part_2_2",
          "dominance sparse partition resolves its output suffix");

    const cli::GrmParseResult sparse = parse(extend(base_arguments(), {"--sparse-cutoff", "-0.25"}));
    check(sparse.should_run_ && sparse.command_.use_v2_module_ && sparse.command_.sparse_output_ &&
              sparse.command_.sparse_cutoff_ == -0.25 && sparse.command_.runtime_.out_ == "out",
          "an explicit finite sparse cutoff needs no partition: " + sparse.error_message_);

    const cli::GrmParseResult scientific = parse(extend(base_arguments(), {"--sparse-cutoff", "1e-3"}));
    check(scientific.should_run_ && scientific.command_.sparse_cutoff_ == 1e-3,
          "a scientific sparse cutoff parses: " + scientific.error_message_);

    const cli::GrmParseResult dominance_only_sparse = parse(
        extend(base_arguments(), {"--dominance", "--sparse-cutoff", "0.3"}));
    check(dominance_only_sparse.should_run_ && dominance_only_sparse.command_.dominance_ &&
              dominance_only_sparse.command_.sparse_output_,
          "dominance with a sparse cutoff and no partition parses: " + dominance_only_sparse.error_message_);

    const cli::GrmParseResult chr_in_span =
        parse(extend(base_arguments(), {"--part", "2", "1", "--chr", "5"}));
    check(chr_in_span.should_run_ && chr_in_span.command_.input_.chr_ == 5,
          "an additive v2 partition may pin one autosome: " + chr_in_span.error_message_);

    // X mode never forces the autosome span, so the explicit chromosome and
    // autosome selections survive; the mtd algorithm composes with X too.
    const cli::GrmParseResult xchr_explicit_chr = parse(
        extend(base_arguments(), {"--part", "2", "1", "--xchr", "--chr", "23"}));
    check(xchr_explicit_chr.should_run_ && xchr_explicit_chr.command_.xchr_ &&
              xchr_explicit_chr.command_.input_.chr_ == 23 &&
              xchr_explicit_chr.command_.runtime_.out_ == "out.part_2_1",
          "an X partition keeps an explicit chromosome: " + xchr_explicit_chr.error_message_);
    const cli::GrmParseResult xchr_explicit_autosome =
        parse(extend(base_arguments(), {"--part", "2", "1", "--xchr", "--autosome"}));
    check(xchr_explicit_autosome.should_run_ && xchr_explicit_autosome.command_.xchr_ &&
              xchr_explicit_autosome.command_.input_.autosome_,
          "an X partition keeps the explicit autosome span: " + xchr_explicit_autosome.error_message_);
    const cli::GrmParseResult xchr_autosome_inside = parse(
        extend(base_arguments(), {"--part", "2", "1", "--xchr", "--autosome", "--chr", "5"}));
    check(xchr_autosome_inside.should_run_ && xchr_autosome_inside.command_.input_.chr_ == 5,
          "an X partition keeps an explicit chromosome inside the autosome span: " +
              xchr_autosome_inside.error_message_);
    expect_usage_error("xchr autosome with a chromosome outside the span",
                       extend(base_arguments(), {"--part", "2", "1", "--xchr", "--autosome", "--chr", "23"}));
    const cli::GrmParseResult xchr_algorithm = parse(
        extend(base_arguments(), {"--part", "2", "1", "--xchr", "--algorithm", "1", "--sparse-cutoff"}));
    check(xchr_algorithm.should_run_ && xchr_algorithm.command_.algorithm_ == 1 &&
              xchr_algorithm.command_.sparse_output_,
          "the mtd algorithm composes with an X partition: " + xchr_algorithm.error_message_);

    const cli::GrmParseResult xchr = parse(extend(
        base_arguments(),
        {"--part", "2", "1", "--xchr", "--update-sex", path_text(files.sex_), "--xchr-dc", "0",
         "--sparse-cutoff", "0.1"}));
    check(xchr.should_run_ && xchr.command_.xchr_ && xchr.command_.xchr_dosage_compensation_ == 0 &&
              xchr.command_.sparse_cutoff_ == 0.1 && xchr.command_.runtime_.out_ == "out.part_2_1",
          "X partition, dosage compensation and sparse output compose: " + xchr.error_message_);

    const cli::GrmParseResult xchr_raw_dc = parse(extend(
        base_arguments(), {"--part", "1", "1", "--xchr", "--update-sex", path_text(files.sex_), "--dc", "1"}));
    check(xchr_raw_dc.should_run_ && xchr_raw_dc.command_.dos_dc_ == 1,
          "raw X dosage spelling remains available in v2: " + xchr_raw_dc.error_message_);
    const cli::GrmParseResult matching_xchr_dc = parse(extend(
        base_arguments(),
        {"--part", "1", "1", "--xchr", "--update-sex", path_text(files.sex_), "--dc", "1", "--xchr-dc", "1"}));
    check(matching_xchr_dc.should_run_, "matching X dosage spellings compose: " + matching_xchr_dc.error_message_);
    expect_usage_error("conflicting X dosage spellings",
                       extend(base_arguments(),
                              {"--part", "1", "1", "--xchr", "--update-sex", path_text(files.sex_), "--dc", "0",
                               "--xchr-dc", "1"}));

    const cli::GrmParseResult raw_full_sample = parse(extend(base_arguments(), {"--raw-full-sample"}));
    check(raw_full_sample.should_run_ && raw_full_sample.command_.use_v2_module_ &&
              raw_full_sample.command_.runtime_.out_ == "out",
          "internal full-sample marker selects v2 without a part suffix: " + raw_full_sample.error_message_);
    const cli::GrmParseResult ordinary_build = parse(base_arguments());
    check(ordinary_build.should_run_ && !ordinary_build.command_.use_v2_module_ &&
              ordinary_build.command_.runtime_.out_ == "out",
          "ordinary typed build keeps its workflow and output name: " + ordinary_build.error_message_);
    const cli::GrmParseResult explicit_part = parse(extend(base_arguments(), {"--part", "1", "1"}));
    check(explicit_part.should_run_ && explicit_part.command_.runtime_.out_ == "out.part_1_1",
          "explicit typed partition keeps its suffix: " + explicit_part.error_message_);
}

void check_v2_option_boundaries() {
    expect_usage_error("autosome-num zero", extend(base_arguments(), {"--part", "2", "1", "--autosome-num", "0"}));
    expect_usage_error("autosome-num above 100",
                       extend(base_arguments(), {"--part", "2", "1", "--autosome-num", "101"}));
    expect_usage_error("algorithm invalid", extend(base_arguments(), {"--part", "2", "1", "--algorithm", "2"}));
    expect_usage_error("algorithm negative", extend(base_arguments(), {"--part", "2", "1", "--algorithm", "-1"}));
    expect_usage_error("xchr-dc invalid", extend(base_arguments(), {"--part", "2", "1", "--xchr", "--xchr-dc", "2"}));
    expect_usage_error("partition total overflow",
                       extend(base_arguments(), {"--part", "99999999999999", "1"}));
    expect_usage_error("partition junk value", extend(base_arguments(), {"--part", "abc", "1"}));
    expect_usage_error("sparse-cutoff junk", extend(base_arguments(), {"--sparse-cutoff", "abc"}));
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
    for (const std::string& value : {"nan", "inf", "-inf"}) {
        expect_usage_error("sparse-cutoff " + value,
                           extend(base_arguments(), {"--sparse-cutoff", value}));
        expect_usage_error("geno " + value,
                           extend(base_arguments(), {"--part", "2", "1", "--geno", value}));
    }
}

void check_region_filters(const TempFiles& files) {
    const cli::GrmParseResult combined = parse(extend(
        base_arguments(),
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
    const cli::GrmParseResult reverse = parse(extend(
        base_arguments(), {"--exclude-snp", "rs2", "--extract-region-snp", "rs1", "50"}));
    if (check(reverse.should_run_, "regions reverse: " + reverse.error_message_)) {
        check(reverse.command_.region_.exclude_snp_ == "rs2", "regions reverse: exclude-snp");
        check(reverse.command_.region_.extract_region_snp_ == "rs1" &&
                  reverse.command_.region_.extract_region_snp_kb_ == 50,
              "regions reverse: extract-region-snp keeps kb");
    }

    expect_usage_error("regions extract conflict",
                       extend(base_arguments(), {"--extract-snp", "rs1", "--extract-region-snp", "rs1", "2"}));
    expect_usage_error("regions exclude conflict",
                       extend(base_arguments(), {"--exclude-snp", "rs1", "--exclude-region-snp", "rs1", "2"}));
    expect_usage_error("regions window zero",
                       extend(base_arguments(), {"--extract-region-snp", "rs1", "0"}));
    expect_usage_error("regions window high",
                       extend(base_arguments(), {"--extract-region-snp", "rs1", "100001"}));
    expect_usage_error("regions window not integer",
                       extend(base_arguments(), {"--extract-region-snp", "rs1", "abc"}));
    expect_usage_error("regions chromosome zero",
                       extend(base_arguments(), {"--extract-region-bp", "0", "100", "2"}));
    expect_usage_error("regions chromosome high",
                       extend(base_arguments(), {"--exclude-region-bp", "101", "100", "2"}));
    expect_usage_error("regions window mismatch",
                       extend(base_arguments(), {"--extract-region-snp", "rs1", "2",
                                                 "--exclude-region-bp", "1", "100", "3"}));

    // Dose files have no marker table; only the single-SNP pair applies.
    const std::vector<std::string> dosage_base = {
        "grm", "build", "--dosage-mach", path_text(files.dose_), path_text(files.info_), "--out", "out"};
    for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp"}) {
        expect_usage_error("regions dosage " + flag, extend(dosage_base, {flag, "rs1", "2"}));
    }
    for (const std::string& flag : {"--extract-region-bp", "--exclude-region-bp"}) {
        expect_usage_error("regions dosage " + flag, extend(dosage_base, {flag, "1", "100", "2"}));
    }
    const cli::GrmParseResult dosage_snp = parse(extend(dosage_base, {"--extract-snp", "rs1"}));
    check(dosage_snp.should_run_ && dosage_snp.command_.region_.extract_snp_ == "rs1",
          "regions dosage: the single-SNP pair stays available");

    // The v2 builder never read any region filter.
    const std::vector<std::pair<std::string, std::vector<std::string>>> v2_flags = {
        {"--extract-snp", {"rs1"}},
        {"--exclude-snp", {"rs2"}},
        {"--extract-region-snp", {"rs1", "2"}},
        {"--exclude-region-snp", {"rs2", "2"}},
        {"--extract-region-bp", {"1", "100", "2"}},
        {"--exclude-region-bp", {"1", "100", "2"}},
    };
    for (const auto& [flag, values] : v2_flags) {
        std::vector<std::string> extra = {flag};
        extra.insert(extra.end(), values.begin(), values.end());
        expect_usage_error("regions v2 " + flag, extend(extend(base_arguments(), {"--part", "1", "1"}), extra));
    }
    for (const auto& [flag, values] : v2_flags) {
        std::vector<std::string> extra = {flag};
        extra.insert(extra.end(), values.begin(), values.end());
        expect_usage_error("regions sparse " + flag,
                           extend(extend(base_arguments(), {"--sparse-cutoff"}), extra));
    }

    // A valid --rm-high-ld used to overwrite the errors above: the build
    // branch assigned its own checks without looking at error first.
    const cli::GrmParseResult kept = parse(extend(
        base_arguments(),
        {"--extract-snp", "rs1", "--extract-region-snp", "rs1", "2", "--rm-high-ld", "0.8"}));
    check(!kept.should_run_ && kept.exit_code_ == 2 &&
              kept.error_message_ == "--extract-snp and --extract-region-snp are mutually exclusive",
          "regions extract conflict with rm-high-ld: " + kept.error_message_);
    const cli::GrmParseResult kept_v2 = parse(extend(
        base_arguments(), {"--part", "1", "1", "--extract-snp", "rs1", "--rm-high-ld", "0.8"}));
    check(!kept_v2.should_run_ && kept_v2.exit_code_ == 2 &&
              kept_v2.error_message_ ==
                  "--extract-snp is not valid with --part, --sparse-cutoff, BGEN or PGEN input",
          "regions v2 with rm-high-ld: " + kept_v2.error_message_);
    for (const std::string& flag : {"--extract-region-bp", "--exclude-region-bp"}) {
        expect_usage_error("regions dosage " + flag + " with rm-high-ld",
                           extend(dosage_base, {flag, "1", "100", "2", "--rm-high-ld", "0.8"}));
    }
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
    expect_usage_error("max-maf above half", extend(base_arguments(), {"--max-maf", "0.6"}));
    expect_usage_error("maf above max-maf",
                       extend(base_arguments(), {"--maf", "0.4", "--max-maf", "0.2"}));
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
    expect_usage_error("partition missing index", extend(base_arguments(), {"--part", "2"}));
    expect_usage_error("partition extra index", extend(base_arguments(), {"--part", "2", "1", "1"}));
    expect_usage_error("partition zero total", extend(base_arguments(), {"--part", "0", "1"}));
    expect_usage_error("partition zero index", extend(base_arguments(), {"--part", "2", "0"}));
    expect_usage_error("partition negative total", extend(base_arguments(), {"--part", "-2", "1"}));
    expect_usage_error("partition non-integer", extend(base_arguments(), {"--part", "2.5", "1"}));
    expect_usage_error("partition index above total", extend(base_arguments(), {"--part", "2", "3"}));
    expect_usage_error("geno without v2", extend(base_arguments(), {"--geno", "0.8"}));
    expect_usage_error("autosome-num without v2", extend(base_arguments(), {"--autosome-num", "22"}));
    expect_usage_error("xchr-dc without v2", extend(base_arguments(), {"--xchr", "--xchr-dc", "0"}));
    expect_usage_error("xchr-dc without xchr", extend(base_arguments(), {"--part", "2", "1", "--xchr-dc", "0"}));
    expect_usage_error("geno below range", extend(base_arguments(), {"--part", "2", "1", "--geno", "-0.1"}));
    expect_usage_error("geno above range", extend(base_arguments(), {"--part", "2", "1", "--geno", "1.1"}));
    expect_usage_error("v2 with gzip", extend(base_arguments(), {"--part", "2", "1", "--output-format", "gz"}));
    expect_usage_error("v2 with inbred", extend(base_arguments(), {"--part", "2", "1", "--inbred"}));
    expect_usage_error("v2 with f3", extend(base_arguments(), {"--part", "2", "1", "--f3-diagonal"}));
    expect_usage_error("v2 with subpopulation",
                       extend(base_arguments(), {"--part", "2", "1", "--subpopulation-file", path_text(files.subpopulation_)}));
    expect_usage_error("v2 with high-LD filter", extend(base_arguments(), {"--part", "2", "1", "--rm-high-ld", "0.5"}));
    // The dosage workflow builds one complete GRM: partition and sparse
    // modifiers have nothing to act on there.
    const std::vector<std::string> dosage_base = {
        "grm", "build", "--dosage-mach", path_text(files.dose_), path_text(files.info_), "--out", "out"};
    expect_usage_error("dosage --part", extend(dosage_base, {"--part", "2", "1"}));
    expect_usage_error("dosage --sparse-cutoff", extend(dosage_base, {"--sparse-cutoff"}));
    expect_usage_error("dosage --sparse-cutoff value", extend(dosage_base, {"--sparse-cutoff", "0.2"}));
    const cli::GrmParseResult kept_part = parse(extend(dosage_base, {"--part", "2", "1"}));
    check(!kept_part.should_run_ && kept_part.error_message_ == "--part is not valid with dosage input",
          "dosage --part message: " + kept_part.error_message_);
    // ADR 0003 requires the dosage-quality options to have a dosage source,
    // while dosage dominance stays a supported GRM feature.
    expect_usage_error("imput-rsq without dosage", extend(base_arguments(), {"--imput-rsq", "0.3"}));
    expect_usage_error("update-imput-rsq without dosage",
                       extend(base_arguments(), {"--update-imput-rsq", path_text(files.rsq_)}));
    expect_usage_error("both imput-rsq options without dosage",
                       extend(base_arguments(),
                              {"--imput-rsq", "0.3", "--update-imput-rsq", path_text(files.rsq_)}));
    const cli::GrmParseResult kept_imput = parse(extend(base_arguments(), {"--imput-rsq", "0.3"}));
    check(!kept_imput.should_run_ && kept_imput.exit_code_ == 2 &&
              kept_imput.error_message_ == "--imput-rsq and --update-imput-rsq require dosage input",
          "imput-rsq without dosage message: " + kept_imput.error_message_);
    const cli::GrmParseResult dosage_imput = parse(extend(dosage_base, {"--imput-rsq", "0.3"}));
    check(dosage_imput.should_run_ && dosage_imput.command_.dosage_.imput_rsq_ == 0.3,
          "dosage --imput-rsq stays valid: " + dosage_imput.error_message_);
    const cli::GrmParseResult dosage_dominance = parse(extend(dosage_base, {"--dominance"}));
    check(dosage_dominance.should_run_ && dosage_dominance.command_.dominance_,
          "dosage --dominance stays valid: " + dosage_dominance.error_message_);
    expect_usage_error("additive v2 chromosome outside autosomes",
                       extend(base_arguments(), {"--part", "2", "1", "--chr", "23"}));

    // --dominance alone (without --xchr) stays valid, mirroring the legacy
    // --make-grm-d triggers; --xchr alone stays valid as well.
    const cli::GrmParseResult dominance = parse(extend(base_arguments(), {"--dominance"}));
    check(dominance.should_run_, "dominance alone must parse: " + dominance.error_message_);
}

void check_config_file(const TempFiles& files) {
    const std::filesystem::path config = files.directory_ / "grm_config.ini";
    {
        std::ofstream stream(config);
        stream << "bfile = data\nout = config_out\nmaf = 0.1\n";
    }

    const cli::GrmParseResult after_action =
        parse({"grm", "build", "--config", path_text(config)});
    check(after_action.should_run_, "config after action: " + after_action.error_message_);
    check(after_action.command_.input_.bfile_ == "data", "config after action: bfile");
    check(after_action.command_.runtime_.out_ == "config_out", "config after action: out");
    check(after_action.command_.input_.maf_ == 0.1, "config after action: maf");

    const cli::GrmParseResult before_action =
        parse({"grm", "--config", path_text(config), "build"});
    check(before_action.should_run_, "config before action: " + before_action.error_message_);
    check(before_action.command_.runtime_.out_ == "config_out", "config before action: out");

    const cli::GrmParseResult overridden = parse(
        {"grm", "build", "--config", path_text(config), "--out", "cli_out", "--maf", "0.2"});
    check(overridden.should_run_, "config CLI override: " + overridden.error_message_);
    check(overridden.command_.runtime_.out_ == "cli_out", "config CLI override: out");
    check(overridden.command_.input_.maf_ == 0.2, "config CLI override: maf");

    const cli::GrmParseResult missing =
        parse({"grm", "build", "--config", path_text(files.directory_ / "missing.ini")});
    check(!missing.should_run_ && missing.exit_code_ == 2, "missing config: exit code 2");
    check(missing.error_message_.find("was not readable") != std::string::npos,
          "missing config: diagnostic names the unreadable file");

    const cli::GrmParseResult equals_form =
        parse({"grm", "build", "--config=" + path_text(config)});
    check(equals_form.should_run_, "config equals form: " + equals_form.error_message_);
    check(equals_form.command_.runtime_.out_ == "config_out", "config equals form: out");

    const cli::GrmParseResult help_wins =
        parse({"grm", "build", "--config", path_text(files.directory_ / "missing.ini"), "--help"});
    check(!help_wins.should_run_ && help_wins.exit_code_ == 0, "missing config with help: exit 0");
    check(!help_wins.help_text_.empty(), "missing config with help: help text");
}

void check_help() {
    const cli::GrmParseResult root = parse({"grm", "--help"});
    check(!root.should_run_ && root.exit_code_ == 0, "root help: exit code 0 expected");
    check(!root.help_text_.empty(), "root help: help text expected");
    check(root.help_text_.find("build") != std::string::npos, "root help: mentions the actions");
    check(root.help_text_.find("--config") != std::string::npos, "root help: lists --config");

    const cli::GrmParseResult build = parse({"grm", "build", "--help"});
    check(!build.should_run_ && build.exit_code_ == 0, "build help: exit code 0 expected");
    check(build.help_text_.find("--algorithm") != std::string::npos, "build help: lists --algorithm");
    check(build.help_text_.find("--output-format") != std::string::npos,
          "build help: lists --output-format");
    check(build.help_text_.find("--subpopulation-file") != std::string::npos,
          "build help: lists --subpopulation-file");
    check(build.help_text_.find("--device") != std::string::npos &&
              build.help_text_.find("--gpu-id") != std::string::npos,
          "build help: lists --device and --gpu-id");
    check(build.help_text_.find("--part") != std::string::npos &&
              build.help_text_.find("--sparse-cutoff") != std::string::npos &&
              build.help_text_.find("--geno") != std::string::npos &&
              build.help_text_.find("--xchr-dc") != std::string::npos,
          "build help: lists the partition and dosage modifiers");
    check(build.help_text_.find("--raw-full-sample") == std::string::npos,
          "build help: hides the internal full-sample marker");
    check(build.help_text_.find("--extract-snp") != std::string::npos &&
              build.help_text_.find("--extract-region-bp") != std::string::npos,
          "build help: lists the shared region filters");
    check(build.help_text_.find("v2") == std::string::npos,
          "build help: no internal implementation jargon");

    const cli::GrmParseResult short_flag = parse({"grm", "build", "-h"});
    check(!short_flag.should_run_ && short_flag.exit_code_ == 0, "build -h: exit code 0 expected");

    // Help short-circuits the required options, the input rule and the
    // cross-option conflicts.
    const cli::GrmParseResult bare_build = parse({"grm", "build", "--xchr", "--dominance", "--help"});
    check(!bare_build.should_run_ && bare_build.exit_code_ == 0,
          "help wins over cross-option conflicts: exit code 0 expected");
}

void check_device_options() {
    const cli::GrmParseResult cuda_build =
        parse({"grm", "build", "--bfile", "sample", "--out", "out", "--device", "cuda", "--gpu-id", "1"});
    check(cuda_build.should_run_, "cuda build parses: " + cuda_build.error_message_);
    check(cuda_build.command_.device_ == "cuda" && cuda_build.command_.gpu_id_ == 1,
          "cuda build records device and gpu_id");

    const cli::GrmParseResult metal_build =
        parse({"grm", "build", "--bfile", "sample", "--out", "out", "--device", "metal", "--gpu-id", "0"});
    check(metal_build.should_run_, "metal build parses: " + metal_build.error_message_);
    check(metal_build.command_.device_ == "metal" && metal_build.command_.gpu_id_ == 0,
          "metal build records device and gpu_id");

    const cli::GrmParseResult bad_device =
        parse({"grm", "build", "--bfile", "sample", "--out", "out", "--device", "tpu"});
    check(!bad_device.should_run_ && bad_device.exit_code_ == 2, "unknown device rejected");

    const cli::GrmParseResult gpu_without_cuda =
        parse({"grm", "build", "--bfile", "sample", "--out", "out", "--gpu-id", "0"});
    check(!gpu_without_cuda.should_run_ && gpu_without_cuda.exit_code_ == 2,
          "--gpu-id without --device cuda rejected");

    const cli::GrmParseResult negative_gpu =
        parse({"grm", "build", "--bfile", "sample", "--out", "out", "--device", "cuda", "--gpu-id", "-1"});
    check(!negative_gpu.should_run_ && negative_gpu.exit_code_ == 2, "negative --gpu-id rejected");

    const cli::GrmParseResult cuda_with_part =
        parse({"grm", "build", "--bfile", "sample", "--out", "out", "--part", "3", "2", "--device", "cuda", "--gpu-id", "1"});
    check(cuda_with_part.should_run_, "--device cuda accepted with --part: " + cuda_with_part.error_message_);
    check(cuda_with_part.command_.use_v2_module_ && cuda_with_part.command_.device_ == "cuda" &&
              cuda_with_part.command_.gpu_id_ == 1,
          "--device cuda with --part records v2 mode, device and gpu_id");

    const cli::GrmParseResult cuda_pca =
        parse({"grm", "pca", "10", "--grm", "sample", "--out", "out", "--device", "cuda", "--gpu-id", "2"});
    check(cuda_pca.should_run_, "cuda pca parses: " + cuda_pca.error_message_);
    check(cuda_pca.command_.action_ == cli::GrmAction::Pca && cuda_pca.command_.device_ == "cuda" &&
              cuda_pca.command_.gpu_id_ == 2,
          "cuda pca records device and gpu_id");

    const cli::GrmParseResult pca_gpu_without_cuda =
        parse({"grm", "pca", "10", "--grm", "sample", "--out", "out", "--gpu-id", "0"});
    check(!pca_gpu_without_cuda.should_run_ && pca_gpu_without_cuda.exit_code_ == 2,
          "pca --gpu-id without --device cuda rejected");
}

} // namespace

int main() {
    TempFiles files;
    check_build_defaults();
    check_explicit_mapping(files);
    check_shared_flags(files);
    check_v2_construction(files);
    check_v2_option_boundaries();
    check_non_finite_rejections();
    check_region_filters(files);
    check_usage_errors(files);
    check_config_file(files);
    check_help();
    check_device_options();

    if (failures != 0) {
        std::cerr << failures << " grm CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "grm CLI parser checks passed" << std::endl;
    return 0;
}
