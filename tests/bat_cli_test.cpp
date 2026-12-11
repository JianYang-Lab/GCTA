// Parser unit tests for the migration-period `next fastbat|mbat|acat` command
// trees. The tests only exercise cli::parse_bat_command: every usage error
// must come back as exit code 2 without touching the logger, and help must
// come back as exit code 0, both before any data file is read.

#include "cli/BatCli.h"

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

cli::BatParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_bat_command(static_cast<int>(argv.size()), argv.data());
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments);

// The ExistingFile validators need real files; they live in a directory under
// the ctest working directory (unique per build) and are removed when the
// guard goes out of scope.
struct TempFiles {
    std::filesystem::path directory_;
    std::filesystem::path summary_;
    std::filesystem::path genes_;
    std::filesystem::path sets_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;
    std::filesystem::path extract_;
    std::filesystem::path exclude_;
    std::filesystem::path ref_allele_;
    std::filesystem::path freq_;
    std::filesystem::path acat_genes_;
    std::filesystem::path acat_snps_;

    TempFiles() : directory_(std::filesystem::path("bat_cli_test_files")) {
        std::filesystem::create_directories(directory_);
        summary_ = write("summary.ma", "SNP A1 A2 freq b se p N\nrs1 A G 0.3 0.1 0.01 1e-6 500\n");
        genes_ = write("genes.txt", "1 1001 1002 GENE1\n");
        sets_ = write("sets.txt", "SET1 rs1 END\n");
        keep_ = write("keep.txt", "fam1 ind1\n");
        remove_ = write("remove.txt", "fam1 ind2\n");
        extract_ = write("extract.txt", "rs1\n");
        exclude_ = write("exclude.txt", "rs2\n");
        ref_allele_ = write("ref.txt", "rs1 A G 0.3\n");
        freq_ = write("freq.txt", "rs1 0.3\n");
        acat_genes_ = write("acat_genes.txt", "1 100 200 GENE1\n");
        acat_snps_ = write(
            "acat_snps.txt",
            "CHR SNP POS A1 A2 N AF BETA SE Z LOG10P EXTRA P\n"
            "1 rs1 150 A G 1000 0.02 0 0 0 0 0 0.05\n1 rs2 160 A G 1000 0.03 0 0 0 0 0 0.2\n");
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

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& first_extra,
                                const std::vector<std::string>& second_extra) {
    arguments.insert(arguments.end(), first_extra.begin(), first_extra.end());
    arguments.insert(arguments.end(), second_extra.begin(), second_extra.end());
    return arguments;
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::BatParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

void check_fastbat_gene_defaults(const TempFiles& files) {
    const cli::BatParseResult result =
        parse({"fastbat", "gene", path_text(files.summary_), path_text(files.genes_),
               "--bfile", "data", "--out", "out"});
    if (!check(result.should_run_, "fastbat gene defaults: parse unexpectedly failed: " + result.error_message_))
        return;
    const cli::BatCommand& command = result.command_;
    check(command.action_ == cli::BatAction::FastBatGene, "fastbat gene defaults: wrong action");
    check(command.summary_file_ == path_text(files.summary_), "fastbat gene defaults: summary file");
    check(command.gene_annotation_file_ == path_text(files.genes_), "fastbat gene defaults: gene list");
    check(command.input_.bfile_ == "data", "fastbat gene defaults: bfile");
    check(command.input_.mbfile_.empty(), "fastbat gene defaults: mbfile should be empty");
    check(command.runtime_.out_ == "out", "fastbat gene defaults: out");
    check(command.runtime_.threads_ == 0, "fastbat gene defaults: threads should follow the environment");
    check(command.window_kb_ == 50, "fastbat gene defaults: window should be 50 kb");
    check(command.segment_size_kb_ == 100, "fastbat gene defaults: segment size should stay 100 kb");
    check(command.window_size_ == 0 && command.min_mac_ == 20,
          "fastbat gene defaults: ACAT slice stays at its defaults");
    check(command.ld_rsq_cutoff_ == 0.9, "fastbat gene defaults: ld cutoff should be 0.9");
    check(command.svd_gamma_ == 0.9, "fastbat gene defaults: svd gamma default");
    check(!command.genomic_control_ && command.genomic_control_value_ == -1.0,
          "fastbat gene defaults: genomic control should be off");
    check(!command.write_snpset_, "fastbat gene defaults: write snpset should be off");
    check(!command.print_all_p_, "fastbat gene defaults: print-all-p should be off");
    check(command.snpset_file_.empty() && command.gene_list_file_.empty() && command.snp_list_file_.empty(),
          "fastbat gene defaults: ACAT/set slices stay empty");
    check(command.input_.maf_ == 0.0 && command.input_.max_maf_ == 0.0,
          "fastbat gene defaults: maf filters unset");
    check(command.input_.chr_ == 0 && !command.input_.autosome_,
          "fastbat gene defaults: chromosome unset");
    check(command.frequency_threshold_ == 0.2, "fastbat gene defaults: diff-freq should be 0.2");
}

void check_fastbat_gene_explicit(const TempFiles& files) {
    const std::vector<std::string> arguments = {
        "fastbat", "gene", path_text(files.summary_), path_text(files.genes_), "--mbfile", "files.list",
        "--out", "out", "--window-kb", "500", "--ld-cutoff", "0.5",
        "--genomic-control", "2.5", "--write-snpset", "--keep", path_text(files.keep_),
        "--remove", path_text(files.remove_), "--extract", path_text(files.extract_),
        "--exclude", path_text(files.exclude_), "--chr", "5", "--autosome", "--maf", "0.05",
        "--max-maf", "0.4", "--update-ref-allele", path_text(files.ref_allele_),
        "--update-freq", path_text(files.freq_), "--threads", "8", "--diff-freq", "0.1"};
    const cli::BatParseResult result = parse(arguments);
    if (!check(result.should_run_, "fastbat gene explicit: parse unexpectedly failed: " + result.error_message_))
        return;
    const cli::BatCommand& command = result.command_;
    check(command.frequency_threshold_ == 0.1, "fastbat gene explicit: diff freq");
    check(command.input_.mbfile_ == "files.list", "fastbat gene explicit: mbfile");
    check(command.window_kb_ == 500, "fastbat gene explicit: window kb");
    check(command.ld_rsq_cutoff_ == 0.5, "fastbat gene explicit: ld cutoff");
    check(command.genomic_control_ && command.genomic_control_value_ == 2.5,
          "fastbat gene explicit: genomic control value");
    check(command.write_snpset_, "fastbat gene explicit: write snpset");
    check(command.input_.keep_file_ == path_text(files.keep_), "fastbat gene explicit: keep");
    check(command.input_.remove_file_ == path_text(files.remove_), "fastbat gene explicit: remove");
    check(command.input_.extract_file_ == path_text(files.extract_), "fastbat gene explicit: extract");
    check(command.input_.exclude_file_ == path_text(files.exclude_), "fastbat gene explicit: exclude");
    check(command.input_.chr_ == 5, "fastbat gene explicit: chr");
    check(command.input_.autosome_, "fastbat gene explicit: autosome");
    check(command.input_.maf_ == 0.05, "fastbat gene explicit: maf");
    check(command.input_.max_maf_ == 0.4, "fastbat gene explicit: max maf");
    check(command.input_.update_ref_allele_file_ == path_text(files.ref_allele_),
          "fastbat gene explicit: update-ref-allele");
    check(command.input_.update_freq_file_ == path_text(files.freq_),
          "fastbat gene explicit: update-freq");
    check(command.runtime_.threads_ == 8, "fastbat gene explicit: threads");
}

void check_fastbat_set_and_segment(const TempFiles& files) {
    const std::vector<std::string> set_base = {"fastbat", "set", path_text(files.summary_),
                                               path_text(files.sets_), "--bfile", "data"};
    const cli::BatParseResult set_result = parse(extend(set_base, {"--out", "out"}));
    if (!check(set_result.should_run_, "fastbat set: parse failed: " + set_result.error_message_)) return;
    check(set_result.command_.action_ == cli::BatAction::FastBatSet, "fastbat set: wrong action");
    check(set_result.command_.snpset_file_ == path_text(files.sets_), "fastbat set: positional set list");
    check(set_result.command_.gene_annotation_file_.empty(), "fastbat set: no gene annotation");
    check(set_result.command_.window_kb_ == 50 && set_result.command_.ld_rsq_cutoff_ == 0.9,
          "fastbat set: modifiers keep their defaults");

    const cli::BatParseResult segment_default =
        parse({"fastbat", "segment", path_text(files.summary_), "--bfile", "data", "--out", "out"});
    if (!check(segment_default.should_run_,
               "fastbat segment: parse failed: " + segment_default.error_message_))
        return;
    check(segment_default.command_.action_ == cli::BatAction::FastBatSegment,
          "fastbat segment: wrong action");
    check(segment_default.command_.segment_size_kb_ == 100,
          "fastbat segment: default size should be 100 kb");

    const cli::BatParseResult segment_explicit =
        parse({"fastbat", "segment", path_text(files.summary_), "10", "--bfile", "data", "--out", "out",
               "--write-snpset", "--ld-cutoff", "0.2", "--genomic-control", "auto", "--diff-freq", "1"});
    if (!check(segment_explicit.should_run_,
               "fastbat segment explicit: parse failed: " + segment_explicit.error_message_))
        return;
    check(segment_explicit.command_.segment_size_kb_ == 10, "fastbat segment explicit: size");
    check(segment_explicit.command_.write_snpset_, "fastbat segment explicit: write snpset");
    check(segment_explicit.command_.ld_rsq_cutoff_ == 0.2, "fastbat segment explicit: ld cutoff");
    check(segment_explicit.command_.genomic_control_ && segment_explicit.command_.genomic_control_value_ == -1.0,
          "fastbat segment explicit: genomic control auto");
    check(segment_explicit.command_.frequency_threshold_ == 1.0,
          "fastbat segment explicit: --diff-freq 1 disables the frequency check");

    // --diff-freq reaches the summary-statistics check of every fastbat/mbat
    // action; 0 is the strictest inclusive bound.
    const cli::BatParseResult set_strict = parse(extend(set_base, {"--out", "out", "--diff-freq", "0"}));
    check(set_strict.should_run_ && set_strict.command_.frequency_threshold_ == 0.0,
          "fastbat set: --diff-freq 0 maps to the typed threshold: " + set_strict.error_message_);

    // The window only applies to the gene actions; set and segment reject it.
    expect_usage_error("fastbat set window", extend(set_base, {"--out", "out", "--window-kb", "10"}));
    expect_usage_error("fastbat segment window",
                       {"fastbat", "segment", path_text(files.summary_), "--bfile", "data", "--out", "out",
                        "--window-kb", "10"});
}

void check_mbat(const TempFiles& files) {
    const std::vector<std::string> gene_base = {"mbat", "gene", path_text(files.summary_),
                                                path_text(files.genes_), "--bfile", "data"};
    const cli::BatParseResult gene_result = parse(extend(gene_base, {"--out", "out"}));
    if (!check(gene_result.should_run_, "mbat gene: parse failed: " + gene_result.error_message_)) return;
    check(gene_result.command_.action_ == cli::BatAction::MBatGene, "mbat gene: wrong action");
    check(gene_result.command_.window_kb_ == 50 && gene_result.command_.svd_gamma_ == 0.9,
          "mbat gene: defaults match the legacy flags");
    check(!gene_result.command_.print_all_p_ && !gene_result.command_.write_snpset_,
          "mbat gene: flags default to off");

    const cli::BatParseResult gene_explicit =
        parse(extend(gene_base, {"--out", "out", "--window-kb", "1000", "--svd-gamma", "0.95",
                                 "--print-all-p", "--write-snpset", "--ld-cutoff", "0.1", "--diff-freq", "0.3"}));
    if (!check(gene_explicit.should_run_, "mbat gene explicit: parse failed: " + gene_explicit.error_message_))
        return;
    check(gene_explicit.command_.window_kb_ == 1000, "mbat gene explicit: window ceiling accepted");
    check(gene_explicit.command_.svd_gamma_ == 0.95, "mbat gene explicit: svd gamma");
    check(gene_explicit.command_.print_all_p_, "mbat gene explicit: print-all-p");
    check(gene_explicit.command_.write_snpset_, "mbat gene explicit: write snpset");
    check(gene_explicit.command_.ld_rsq_cutoff_ == 0.1, "mbat gene explicit: ld cutoff");
    check(gene_explicit.command_.frequency_threshold_ == 0.3, "mbat gene explicit: diff freq");

    const std::vector<std::string> set_base = {"mbat", "set", path_text(files.summary_),
                                               path_text(files.sets_), "--bfile", "data"};
    const cli::BatParseResult set_result =
        parse(extend(set_base, {"--out", "out", "--svd-gamma", "0.81", "--print-all-p", "--diff-freq", "1"}));
    if (!check(set_result.should_run_, "mbat set: parse failed: " + set_result.error_message_)) return;
    check(set_result.command_.action_ == cli::BatAction::MBatSet, "mbat set: wrong action");
    check(set_result.command_.snpset_file_ == path_text(files.sets_), "mbat set: positional set list");
    check(set_result.command_.svd_gamma_ == 0.81 && set_result.command_.print_all_p_,
          "mbat set: svd gamma and print-all-p");
    check(set_result.command_.frequency_threshold_ == 1.0, "mbat set: diff freq");

    expect_usage_error("mbat set window", extend(set_base, {"--out", "out", "--window-kb", "10"}));
    expect_usage_error("fastbat rejects svd gamma",
                       {"fastbat", "gene", path_text(files.summary_), path_text(files.genes_), "--bfile",
                        "data", "--out", "out", "--svd-gamma", "0.9"});
    expect_usage_error("fastbat rejects print-all-p",
                       {"fastbat", "set", path_text(files.summary_), path_text(files.sets_), "--bfile",
                        "data", "--out", "out", "--print-all-p"});
}

void check_acat(const TempFiles& files) {
    const std::vector<std::string> base = {"acat", "--gene-list", path_text(files.acat_genes_),
                                           "--snp-list", path_text(files.acat_snps_), "--out", "result.csv"};
    const cli::BatParseResult result = parse(base);
    if (!check(result.should_run_, "acat defaults: parse failed: " + result.error_message_)) return;
    const cli::BatCommand& command = result.command_;
    check(command.action_ == cli::BatAction::Acat, "acat: wrong action");
    check(command.gene_list_file_ == path_text(files.acat_genes_), "acat: gene list");
    check(command.snp_list_file_ == path_text(files.acat_snps_), "acat: snp list");
    check(command.runtime_.out_ == "result.csv", "acat: exact output file name");
    check(command.max_maf_ == 0.01, "acat: max maf should default to 0.01");
    check(command.min_mac_ == 20, "acat: min mac should default to 20");
    check(command.window_size_ == 0, "acat: wind should default to 0");
    check(command.input_.bfile_.empty() && command.input_.mbfile_.empty(),
          "acat: no genotype input");
    check(command.runtime_.threads_ == 0 && command.ld_rsq_cutoff_ == 0.9,
          "acat: runtime and BAT modifiers untouched");

    const cli::BatParseResult explicit_result =
        parse(extend(base, {"--max-maf", "0.05", "--min-mac", "100", "--wind", "10"}));
    if (!check(explicit_result.should_run_, "acat explicit: parse failed: " + explicit_result.error_message_))
        return;
    check(explicit_result.command_.max_maf_ == 0.05, "acat explicit: max maf");
    check(explicit_result.command_.min_mac_ == 100, "acat explicit: min mac");
    check(explicit_result.command_.window_size_ == 10, "acat explicit: wind");

    const cli::BatParseResult boundary = parse(extend(base, {"--max-maf", "0.5", "--min-mac", "0", "--wind", "0"}));
    check(boundary.should_run_, "acat boundary values must be accepted: " + boundary.error_message_);

    const cli::BatParseResult aliases =
        parse({"acat", "--gene-list", path_text(files.acat_genes_), "--snp-list",
               path_text(files.acat_snps_), "--out-file", "alias.csv", "--window-bp", "25"});
    check(aliases.should_run_, "acat aliases: " + aliases.error_message_);
    check(aliases.command_.runtime_.out_ == "alias.csv", "acat --out-file: exact output file name");
    check(aliases.command_.window_size_ == 25, "acat --window-bp: window size");
}

void check_genomic_control_forms(const TempFiles& files) {
    const std::vector<std::string> base = {"fastbat", "set", path_text(files.summary_),
                                           path_text(files.sets_), "--bfile", "data", "--out", "out"};
    const cli::BatParseResult boundary = parse(extend(base, {"--genomic-control", "10"}));
    check(boundary.should_run_ && boundary.command_.genomic_control_value_ == 10.0,
          "genomic control: boundary value 10 accepted");
    const cli::BatParseResult value_one =
        parse({"mbat", "gene", path_text(files.summary_), path_text(files.genes_), "--bfile", "data",
               "--out", "out", "--genomic-control", "1"});
    check(value_one.should_run_ && value_one.command_.genomic_control_value_ == 1.0,
          "genomic control: boundary value 1 accepted");
    const cli::BatParseResult auto_spelling =
        parse({"mbat", "set", path_text(files.summary_), path_text(files.sets_), "--bfile", "data",
               "--out", "out", "--genomic-control", "auto"});
    check(auto_spelling.should_run_ && auto_spelling.command_.genomic_control_ &&
              auto_spelling.command_.genomic_control_value_ == -1.0,
          "genomic control: auto spelling");

    // The value is read like std::from_chars: an exponent or a trailing
    // decimal point is a number, while a leading plus sign or space, a
    // hexadecimal form, a magnitude out of range and the NaN and infinity
    // spellings are usage errors.
    const cli::BatParseResult exponent_form = parse(extend(base, {"--genomic-control", "1e0"}));
    check(exponent_form.should_run_ && exponent_form.command_.genomic_control_value_ == 1.0,
          "genomic control: exponent form");
    const cli::BatParseResult trailing_point = parse(extend(base, {"--genomic-control", "2."}));
    check(trailing_point.should_run_ && trailing_point.command_.genomic_control_value_ == 2.0,
          "genomic control: trailing decimal point");
    for (const std::string& spelling : {"+1.5", " 1.5", "0x1.4p0", "10.0001", "1e400", "inf", "nan", "1,5"}) {
        expect_usage_error("genomic control value " + spelling, extend(base, {"--genomic-control", spelling}));
    }

    // The new spec takes exactly one value; the legacy bare flag spelling is
    // not carried over.
    expect_usage_error("genomic control bare flag", extend(base, {"--genomic-control"}));
    expect_usage_error("genomic control bare flag before another option",
                       {"fastbat", "set", path_text(files.summary_), path_text(files.sets_),
                        "--genomic-control", "--bfile", "data", "--out", "out"});
    expect_usage_error("acat rejects genomic control",
                       {"acat", "--gene-list", path_text(files.acat_genes_), "--snp-list",
                        path_text(files.acat_snps_), "--out", "result.csv", "--genomic-control", "auto"});
}

void check_non_finite_rejections(const TempFiles& files) {
    const std::vector<std::string> gene = {"fastbat", "gene", path_text(files.summary_),
                                           path_text(files.genes_), "--bfile", "data", "--out", "out"};
    const std::vector<std::string> set = {"fastbat", "set", path_text(files.summary_),
                                          path_text(files.sets_), "--bfile", "data", "--out", "out"};
    const std::vector<std::string> mbat_gene = {"mbat", "gene", path_text(files.summary_),
                                                path_text(files.genes_), "--bfile", "data", "--out", "out"};
    const std::vector<std::string> acat = {"acat", "--gene-list", path_text(files.acat_genes_),
                                           "--snp-list", path_text(files.acat_snps_), "--out", "result.csv"};

    expect_usage_error("ld cutoff nan", extend(set, {"--ld-cutoff", "nan"}));
    expect_usage_error("ld cutoff inf", extend(set, {"--ld-cutoff", "inf"}));
    expect_usage_error("ld cutoff zero point zero one", extend(set, {"--ld-cutoff", "0.01"}));
    const cli::BatParseResult ld_above_floor = parse(extend(set, {"--ld-cutoff", "0.02"}));
    check(ld_above_floor.should_run_, "ld cutoff 0.02 must be accepted: " + ld_above_floor.error_message_);

    expect_usage_error("svd gamma nan", extend(mbat_gene, {"--svd-gamma", "nan"}));
    expect_usage_error("svd gamma inf", extend(mbat_gene, {"--svd-gamma", "inf"}));
    expect_usage_error("svd gamma at floor", extend(mbat_gene, {"--svd-gamma", "0.8"}));
    const cli::BatParseResult gamma_above_floor = parse(extend(mbat_gene, {"--svd-gamma", "0.8001"}));
    check(gamma_above_floor.should_run_, "svd gamma 0.8001 must be accepted: " + gamma_above_floor.error_message_);
    expect_usage_error("svd gamma at one", extend(mbat_gene, {"--svd-gamma", "1"}));
    expect_usage_error("svd gamma above one", extend(mbat_gene, {"--svd-gamma", "1.5"}));
    const cli::BatParseResult gamma_below_one = parse(extend(mbat_gene, {"--svd-gamma", "0.9999"}));
    check(gamma_below_one.should_run_, "svd gamma 0.9999 must be accepted: " + gamma_below_one.error_message_);

    expect_usage_error("shared maf nan", extend(gene, {"--maf", "nan"}));
    expect_usage_error("shared max maf inf", extend(gene, {"--max-maf", "inf"}));
    expect_usage_error("shared max maf nan", extend(set, {"--max-maf", "nan"}));
    expect_usage_error("shared max maf zero", extend(set, {"--max-maf", "0"}));
    expect_usage_error("shared maf order", extend(set, {"--maf", "0.4", "--max-maf", "0.2"}));

    expect_usage_error("acat max maf nan", extend(acat, {"--max-maf", "nan"}));
    expect_usage_error("acat max maf inf", extend(acat, {"--max-maf", "inf"}));
    expect_usage_error("genomic control nan",
                       {"mbat", "gene", path_text(files.summary_), path_text(files.genes_), "--bfile", "data",
                        "--out", "out", "--genomic-control", "nan"});
    expect_usage_error("genomic control inf",
                       {"mbat", "gene", path_text(files.summary_), path_text(files.genes_), "--bfile", "data",
                        "--out", "out", "--genomic-control", "inf"});
    expect_usage_error("genomic control trailing junk",
                       {"mbat", "gene", path_text(files.summary_), path_text(files.genes_), "--bfile", "data",
                        "--out", "out", "--genomic-control", "2.0junk"});
    expect_usage_error("diff freq nan", extend(gene, {"--diff-freq", "nan"}));
    expect_usage_error("diff freq inf", extend(mbat_gene, {"--diff-freq", "inf"}));

    // The unset shared filters must never trip the finite checks; they are
    // only validated when the option is actually given.
    const cli::BatParseResult unset_filters = parse(set);
    check(unset_filters.should_run_, "unset maf filters must parse: " + unset_filters.error_message_);
    const cli::BatParseResult maf_only = parse(extend(gene, {"--maf", "0.05"}));
    check(maf_only.should_run_, "maf alone must not validate the unset max-maf: " + maf_only.error_message_);
    const cli::BatParseResult max_maf_only = parse(extend(gene, {"--max-maf", "0.4"}));
    check(max_maf_only.should_run_, "max-maf alone must parse: " + max_maf_only.error_message_);
}

void check_usage_errors(const TempFiles& files) {
    const std::string summary = path_text(files.summary_);
    const std::string genes = path_text(files.genes_);
    const std::string sets = path_text(files.sets_);
    const std::string acat_genes = path_text(files.acat_genes_);
    const std::string acat_snps = path_text(files.acat_snps_);

    expect_usage_error("missing out", {"fastbat", "gene", summary, genes, "--bfile", "data"});
    expect_usage_error("no input", {"fastbat", "gene", summary, genes, "--out", "out"});
    expect_usage_error("both inputs", {"fastbat", "gene", summary, genes, "--bfile", "data", "--mbfile",
                                       "list", "--out", "out"});
    const cli::BatParseResult mbfile_prefix =
        parse({"mbat", "set", summary, sets, "--mbfile", "absent.list", "--out", "out"});
    check(mbfile_prefix.should_run_, "mbfile parsing must not read the list: " + mbfile_prefix.error_message_);
    expect_usage_error("missing summary", {"fastbat", "gene", genes, "--bfile", "data", "--out", "out"});
    expect_usage_error("missing gene list", {"fastbat", "gene", summary, "--bfile", "data", "--out", "out"});
    expect_usage_error("missing set list", {"fastbat", "set", summary, "--bfile", "data", "--out", "out"});
    expect_usage_error("summary missing on disk",
                       {"fastbat", "gene", "does_not_exist.ma", genes, "--bfile", "data", "--out", "out"});
    expect_usage_error("gene list missing on disk",
                       {"mbat", "gene", summary, "does_not_exist.txt", "--bfile", "data", "--out", "out"});
    expect_usage_error("set list missing on disk",
                       {"fastbat", "set", summary, "does_not_exist.txt", "--bfile", "data", "--out", "out"});
    expect_usage_error("no action", {"fastbat", summary, genes, "--bfile", "data", "--out", "out"});
    expect_usage_error("unknown action", {"fastbat", "merge", summary, "--out", "out"});
    expect_usage_error("mbat rejects segment", {"mbat", "segment", summary, "--bfile", "data", "--out", "out"});
    // require_subcommand(1) rejects zero and multiple actions at the CLI11
    // layer; a second action word is an unexpected positional everywhere.
    expect_usage_error("multiple actions",
                       {"fastbat", "gene", "set", summary, genes, "--bfile", "data", "--out", "out"});
    expect_usage_error("gene positional junk",
                       {"fastbat", "gene", summary, genes, "junk", "--bfile", "data", "--out", "out"});
    expect_usage_error("window below floor",
                       {"fastbat", "gene", summary, genes, "--bfile", "data", "--out", "out",
                        "--window-kb", "-1"});
    expect_usage_error("window above ceiling",
                       {"mbat", "gene", summary, genes, "--bfile", "data", "--out", "out",
                        "--window-kb", "1001"});
    expect_usage_error("size below floor",
                       {"fastbat", "segment", summary, "9", "--bfile", "data", "--out", "out"});
    expect_usage_error("size above ceiling",
                       {"fastbat", "segment", summary, "10001", "--bfile", "data", "--out", "out"});
    expect_usage_error("size not a number",
                       {"fastbat", "segment", summary, "abc", "--bfile", "data", "--out", "out"});
    expect_usage_error("acat missing gene list", {"acat", "--snp-list", acat_snps, "--out", "result.csv"});
    expect_usage_error("acat missing snp list", {"acat", "--gene-list", acat_genes, "--out", "result.csv"});
    expect_usage_error("acat missing out", {"acat", "--gene-list", acat_genes, "--snp-list", acat_snps});
    expect_usage_error("acat gene list missing on disk",
                       {"acat", "--gene-list", "absent.genes", "--snp-list", acat_snps, "--out", "result.csv"});
    expect_usage_error("acat rejects bfile",
                       {"acat", "--gene-list", acat_genes, "--snp-list", acat_snps, "--out", "result.csv",
                        "--bfile", "data"});
    expect_usage_error("acat rejects threads",
                       {"acat", "--gene-list", acat_genes, "--snp-list", acat_snps, "--out", "result.csv",
                        "--threads", "2"});
    expect_usage_error("acat rejects ld cutoff",
                       {"acat", "--gene-list", acat_genes, "--snp-list", acat_snps, "--out", "result.csv",
                        "--ld-cutoff", "0.5"});
    expect_usage_error("acat rejects write snpset",
                       {"acat", "--gene-list", acat_genes, "--snp-list", acat_snps, "--out", "result.csv",
                        "--write-snpset"});
    expect_usage_error("acat rejects diff freq",
                       {"acat", "--gene-list", acat_genes, "--snp-list", acat_snps, "--out", "result.csv",
                        "--diff-freq", "0.1"});
    expect_usage_error("diff freq negative",
                       {"fastbat", "gene", summary, genes, "--bfile", "data", "--out", "out", "--diff-freq", "-0.1"});
    expect_usage_error("diff freq above one",
                       {"mbat", "set", summary, sets, "--bfile", "data", "--out", "out", "--diff-freq", "1.5"});
    expect_usage_error("acat rejects wind above int range",
                       {"acat", "--gene-list", acat_genes, "--snp-list", acat_snps, "--out", "result.csv",
                        "--wind", "2147483648"});
    expect_usage_error("acat max maf above half",
                       {"acat", "--gene-list", acat_genes, "--snp-list", acat_snps, "--out", "result.csv",
                        "--max-maf", "0.6"});
    expect_usage_error("acat max maf zero",
                       {"acat", "--gene-list", acat_genes, "--snp-list", acat_snps, "--out", "result.csv",
                        "--max-maf", "0"});
    expect_usage_error("acat min mac negative",
                       {"acat", "--gene-list", acat_genes, "--snp-list", acat_snps, "--out", "result.csv",
                        "--min-mac", "-1"});
    expect_usage_error("acat wind negative",
                       {"acat", "--gene-list", acat_genes, "--snp-list", acat_snps, "--out", "result.csv",
                        "--wind", "-1"});
    expect_usage_error("threads zero",
                       {"fastbat", "gene", summary, genes, "--bfile", "data", "--out", "out", "--threads", "0"});
    expect_usage_error("chr above ceiling",
                       {"fastbat", "gene", summary, genes, "--bfile", "data", "--out", "out", "--chr", "101"});
    expect_usage_error("legacy flag rejected",
                       {"fastbat", "gene", summary, genes, "--bfile", "data", "--out", "out", "--fastBAT"});

    // The window and size boundaries are valid.
    const cli::BatParseResult window_zero =
        parse({"fastbat", "gene", summary, genes, "--bfile", "data", "--out", "out", "--window-kb", "0"});
    check(window_zero.should_run_, "window 0 must be accepted: " + window_zero.error_message_);
    const cli::BatParseResult size_ceiling =
        parse({"fastbat", "segment", summary, "10000", "--bfile", "data", "--out", "out"});
    check(size_ceiling.should_run_, "segment size 10000 must be accepted: " + size_ceiling.error_message_);
}

void check_region_filters(const TempFiles& files) {
    const std::string summary = path_text(files.summary_);
    const std::string genes = path_text(files.genes_);
    const std::string sets = path_text(files.sets_);
    const std::vector<std::string> filters = {"--extract-snp", "rs5", "--exclude-region-snp", "rs2",
                                              "50", "--extract-region-bp", "3", "4000", "50"};
    // The five fastbat/mbat actions share the six legacy filters; the windows
    // stay in kb and the shared loader converts them.
    const std::vector<std::vector<std::string>> bases = {
        {"fastbat", "gene", summary, genes, "--bfile", "data", "--out", "out"},
        {"fastbat", "set", summary, sets, "--bfile", "data", "--out", "out"},
        {"fastbat", "segment", summary, "--bfile", "data", "--out", "out"},
        {"mbat", "gene", summary, genes, "--bfile", "data", "--out", "out"},
        {"mbat", "set", summary, sets, "--bfile", "data", "--out", "out"},
    };
    for (const std::vector<std::string>& base : bases) {
        const std::string label = base[0] + " " + base[1];
        const cli::BatParseResult plain = parse(base);
        check(plain.should_run_ && plain.command_.region_.extract_snp_.empty() &&
                  plain.command_.region_.extract_region_kb_ == 0 && plain.command_.region_.exclude_region_bp_ == 0,
              label + ": region defaults unset: " + plain.error_message_);
        const cli::BatParseResult result = parse(extend(base, filters));
        if (!check(result.should_run_, label + ": region filters must parse: " + result.error_message_)) continue;
        const cli::RegionFilterOptions& region = result.command_.region_;
        check(region.extract_snp_ == "rs5", label + ": extract-snp");
        check(region.exclude_region_snp_ == "rs2" && region.exclude_region_snp_kb_ == 50,
              label + ": exclude-region-snp name and window");
        check(region.extract_region_chr_ == 3 && region.extract_region_bp_ == 4000 && region.extract_region_kb_ == 50,
              label + ": extract-region-bp fields");
    }

    // A single-SNP spelling and its region alternative are mutually exclusive,
    // the windows are integers in [1, 100000] kb on one shared value, and the
    // bp chromosome is in [1, 100].
    const std::vector<std::string> gene = bases[0];
    expect_usage_error("extract snp with extract region snp",
                       extend(gene, {"--extract-snp", "rs1", "--extract-region-snp", "rs2", "50"}));
    expect_usage_error("exclude snp with exclude region snp",
                       extend(gene, {"--exclude-snp", "rs1", "--exclude-region-snp", "rs2", "50"}));
    expect_usage_error("region window zero", extend(gene, {"--extract-region-bp", "1", "2000", "0"}));
    expect_usage_error("region window above ceiling",
                       extend(gene, {"--exclude-region-bp", "1", "2000", "100001"}));
    expect_usage_error("region window not an integer", extend(gene, {"--extract-region-snp", "rs1", "x"}));
    expect_usage_error("region chromosome zero", extend(gene, {"--extract-region-bp", "0", "2000", "50"}));
    expect_usage_error("region chromosome above ceiling",
                       extend(gene, {"--exclude-region-bp", "101", "2000", "50"}));
    expect_usage_error("region windows differ",
                       extend(gene, {"--extract-region-snp", "rs1", "50", "--exclude-region-bp", "1", "2000", "60"}));
    // ACAT reads summary p-values only and takes none of the filters.
    expect_usage_error("acat rejects extract snp",
                       {"acat", "--gene-list", path_text(files.acat_genes_), "--snp-list",
                        path_text(files.acat_snps_), "--out", "result.csv", "--extract-snp", "rs1"});
}

void check_family_dispatch() {
    // argv[0] selects the family tree; an unknown family is a usage error.
    const cli::BatParseResult unknown = parse({"fastbatt", "gene", "summary", "genes"});
    check(!unknown.should_run_ && unknown.exit_code_ == 2, "unknown family: exit code 2 expected");
    check(!unknown.error_message_.empty(), "unknown family: error message expected");
    const cli::BatParseResult empty = parse({});
    check(!empty.should_run_ && empty.exit_code_ == 2, "empty command: exit code 2 expected");
}

void check_help(const TempFiles& files) {
    const cli::BatParseResult fastbat = parse({"fastbat", "--help"});
    check(!fastbat.should_run_ && fastbat.exit_code_ == 0, "fastbat help: exit code 0 expected");
    check(!fastbat.help_text_.empty(), "fastbat help: help text expected");
    check(fastbat.help_text_.find("gene") != std::string::npos &&
              fastbat.help_text_.find("segment") != std::string::npos,
          "fastbat help: mentions the actions");

    const cli::BatParseResult gene = parse({"fastbat", "gene", "--help"});
    check(!gene.should_run_ && gene.exit_code_ == 0, "fastbat gene help: exit code 0 expected");
    check(gene.help_text_.find("--window-kb") != std::string::npos, "fastbat gene help: lists --window-kb");
    check(gene.help_text_.find("--ld-cutoff") != std::string::npos, "fastbat gene help: lists --ld-cutoff");

    const cli::BatParseResult mbat_short = parse({"mbat", "set", "-h"});
    check(!mbat_short.should_run_ && mbat_short.exit_code_ == 0, "mbat set -h: exit code 0 expected");
    check(mbat_short.help_text_.find("--svd-gamma") != std::string::npos,
          "mbat set help: lists --svd-gamma");

    const cli::BatParseResult acat = parse({"acat", "--help"});
    check(!acat.should_run_ && acat.exit_code_ == 0, "acat help: exit code 0 expected");
    check(acat.help_text_.find("--gene-list") != std::string::npos, "acat help: lists --gene-list");
    check(acat.help_text_.find("--wind") != std::string::npos, "acat help: lists the --window-bp alias --wind");
    check(acat.help_text_.find("--out-file") != std::string::npos, "acat help: lists the --out alias --out-file");

    // Help short-circuits the required options and the input rule.
    const cli::BatParseResult bare_gene = parse({"mbat", "gene", "--help"});
    check(!bare_gene.should_run_ && bare_gene.exit_code_ == 0, "mbat gene help: exit code 0 expected");
}

} // namespace

int main() {
    TempFiles files;
    check_fastbat_gene_defaults(files);
    check_fastbat_gene_explicit(files);
    check_fastbat_set_and_segment(files);
    check_mbat(files);
    check_acat(files);
    check_genomic_control_forms(files);
    check_non_finite_rejections(files);
    check_usage_errors(files);
    check_region_filters(files);
    check_family_dispatch();
    check_help(files);

    if (failures != 0) {
        std::cerr << failures << " BAT CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "BAT CLI parser checks passed" << std::endl;
    return 0;
}
