// Parser unit tests for the migration-period `next data` command tree.

#include "cli/CliRuntime.h"
#include "cli/DataCli.h"
#include "cli/SharedLoaderOptions.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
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

cli::DataParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_data_command(static_cast<int>(argv.size()), argv.data());
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

cli::DataParseResult expect_ok(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::DataParseResult result = parse(arguments);
    check(result.should_run_, label + ": parse failed: " + result.error_message_);
    check(result.exit_code_ == 0, label + ": exit code should stay 0");
    check(result.error_message_.empty(), label + ": error message should be empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
    return result;
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::DataParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

struct TempFiles {
    std::filesystem::path directory_;
    std::filesystem::path dose_;
    std::filesystem::path info_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;
    std::filesystem::path extract_;
    std::filesystem::path exclude_;
    std::filesystem::path ref_allele_;
    std::filesystem::path freq_;
    std::filesystem::path sex_;
    std::filesystem::path rsq_;
    std::filesystem::path bgen_;
    std::filesystem::path sample_;
    std::filesystem::path raw_list_;
    std::filesystem::path raw_summary_;

    TempFiles() : directory_(std::filesystem::path("data_cli_test_files")) {
        std::filesystem::create_directories(directory_);
        dose_ = write("dose.txt", "rs1 0.1 2\n");
        info_ = write("info.txt", "rs1 0.95 0.1\n");
        keep_ = write("keep.txt", "fam1 ind1\n");
        remove_ = write("remove.txt", "fam1 ind2\n");
        extract_ = write("extract.txt", "rs1\n");
        exclude_ = write("exclude.txt", "rs2\n");
        ref_allele_ = write("ref.txt", "rs1 G\n");
        freq_ = write("freq.txt", "rs1 A 0.3\n");
        sex_ = write("sex.txt", "fam1 ind1 1\n");
        rsq_ = write("rsq.txt", "rs1 0.9\n");
        bgen_ = write("data.bgen", "");
        sample_ = write("data.sample", "");
        raw_list_ = write("raw_files.txt", "sample.txt\n");
        raw_summary_ = write("raw_summary.txt", "Index SNP CHR BP\n");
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

std::vector<std::string> bfile(const std::string& action) {
    return {"data", action, "--bfile", "input", "--out", "out"};
}

std::vector<std::string> dosage(const TempFiles& files, const std::string& action,
                                const std::string& format = "--dosage-mach") {
    return {"data", action, format, path_text(files.dose_), path_text(files.info_),
            "--out", "out"};
}

std::vector<std::string> raw(const TempFiles& files) {
    return {"data", "raw-illumina", path_text(files.raw_list_), path_text(files.raw_summary_),
            "--out", "out"};
}

void check_defaults(const TempFiles& files) {
    const cli::DataParseResult make_bed = expect_ok("make-bed defaults", bfile("make-bed"));
    check(make_bed.command_.action_ == cli::DataAction::MakeBed, "make-bed action");
    check(make_bed.command_.input_.bfile_ == "input", "make-bed bfile");
    check(make_bed.command_.runtime_.out_ == "out", "make-bed out");
    check(make_bed.command_.runtime_.threads_ == 0, "make-bed threads default");
    check(make_bed.command_.input_.autosome_num_ == 22, "make-bed autosome default");
    check(make_bed.command_.geno_rate_ == 1.0, "make-bed geno default");

    const cli::DataParseResult frequency = expect_ok("freq defaults", bfile("freq"));
    check(frequency.command_.action_ == cli::DataAction::Frequency, "freq action");
    check(frequency.command_.geno_rate_ == 1.0, "freq geno default");
    check(frequency.command_.input_.max_maf_ == 0.0, "freq max-maf unset sentinel");

    const cli::DataParseResult frequency_v1 = expect_ok("freq-v1 defaults", bfile("freq-v1"));
    check(frequency_v1.command_.action_ == cli::DataAction::FrequencyV1, "freq-v1 action");

    const cli::DataParseResult frequency_x = expect_ok("freq-x defaults", bfile("freq-x"));
    check(frequency_x.command_.action_ == cli::DataAction::FrequencyX, "freq-x action");
    check(frequency_x.command_.geno_rate_ == 1.0, "freq-x geno default");

    const cli::DataParseResult recode = expect_ok("recode defaults", bfile("recode"));
    check(recode.command_.action_ == cli::DataAction::Recode, "recode action");
    check(recode.command_.recode_method_ == cli::DataRecodeMethod::Raw, "recode raw default");

    const cli::DataParseResult transposed = expect_ok("transposed defaults", bfile("recode-transposed"));
    check(transposed.command_.action_ == cli::DataAction::RecodeTransposed, "transposed action");
    check(transposed.command_.recode_method_ == cli::DataRecodeMethod::Nomiss,
          "transposed nomiss default");

    const cli::DataParseResult sum = expect_ok("sum defaults", bfile("sum-geno-x"));
    check(sum.command_.action_ == cli::DataAction::SumGenoX, "sum action");

    const cli::DataParseResult raw_result = expect_ok("raw defaults", raw(files));
    check(raw_result.command_.action_ == cli::DataAction::RawIllumina, "raw action");
    check(raw_result.command_.raw_file_list_ == path_text(files.raw_list_), "raw file list");
    check(raw_result.command_.raw_summary_file_ == path_text(files.raw_summary_), "raw summary");
    check(raw_result.command_.gencall_ == 0.7, "raw gencall default");
}

void check_shared_mapping(const TempFiles& files) {
    const cli::DataParseResult result = expect_ok(
        "freq explicit",
        {"data", "freq", "--mbfile", "files.list", "--out", "result", "--threads", "4",
         "--keep", path_text(files.keep_), "--remove", path_text(files.remove_),
         "--extract", path_text(files.extract_), "--exclude", path_text(files.exclude_),
         "--chr", "2", "5", "--autosome", "--autosome-num", "30", "--maf", "0.05",
         "--max-maf", "0.4", "--update-ref-allele", path_text(files.ref_allele_),
         "--update-freq", path_text(files.freq_), "--update-sex", path_text(files.sex_),
         "--geno", "0.8"});
    const cli::DataCommand& command = result.command_;
    check(command.input_.mbfile_ == "files.list", "explicit mbfile");
    check(command.input_.keep_file_ == path_text(files.keep_), "explicit keep");
    check(command.input_.remove_file_ == path_text(files.remove_), "explicit remove");
    check(command.input_.extract_file_ == path_text(files.extract_), "explicit extract");
    check(command.input_.exclude_file_ == path_text(files.exclude_), "explicit exclude");
    check(command.input_.chr_ == 2 && command.input_.chr_end_ == 5, "explicit chr range");
    check(command.input_.autosome_ && command.input_.autosome_num_ == 30, "explicit autosome");
    check(command.input_.maf_ == 0.05 && command.input_.max_maf_ == 0.4, "explicit maf");
    check(command.input_.update_ref_allele_file_ == path_text(files.ref_allele_), "explicit ref");
    check(command.input_.update_freq_file_ == path_text(files.freq_), "explicit freq");
    check(command.input_.update_sex_file_ == path_text(files.sex_), "explicit sex");
    check(command.geno_rate_ == 0.8, "explicit geno");
    check(command.runtime_.threads_ == 4 && command.runtime_.out_ == "result", "explicit runtime");

    const cli::DataParseResult single_chr = expect_ok("single chr", extend(bfile("freq"), {"--chr", "7"}));
    check(single_chr.command_.input_.chr_ == 7 && single_chr.command_.input_.chr_end_ == 7,
          "single chr resolves both ends");

    for (const std::string action : {"make-bed", "freq", "freq-x", "recode-transposed", "sum-geno-x"}) {
        const cli::DataParseResult metadata = expect_ok(
            action + " metadata",
            extend(bfile(action), {"--bim", path_text(files.ref_allele_),
                                   "--fam", path_text(files.keep_),
                                   "--pheno", path_text(files.freq_), "--mpheno", "2"}));
        check(metadata.command_.input_.bim_file_ == path_text(files.ref_allele_),
              action + " bim mapping");
        check(metadata.command_.input_.fam_file_ == path_text(files.keep_),
              action + " fam mapping");
        check(metadata.command_.pheno_.phenotype_file_ == path_text(files.freq_),
              action + " pheno mapping");
        check(metadata.command_.pheno_.selected_trait_ == 2, action + " mpheno mapping");
    }
}

void check_sources_and_methods(const TempFiles& files) {
    const cli::DataParseResult multi = expect_ok(
        "make-bed mbfile", {"data", "make-bed", "--mbfile", "files.list", "--out", "out"});
    check(multi.command_.input_.mbfile_ == "files.list", "make-bed mbfile mapping");

    for (const std::string action : {"make-bed", "freq-v1", "recode"}) {
        for (const std::string format : {"--dosage-mach", "--dosage-mach-gz", "--dosage-beagle"}) {
            const cli::DataParseResult result = expect_ok(action + format, dosage(files, action, format));
            check(result.command_.dosage_.dose_file_ == path_text(files.dose_), action + format + " dose");
            check(result.command_.dosage_.info_file_ == path_text(files.info_), action + format + " info");
            const cli::DosageFormat expected = format == "--dosage-mach"      ? cli::DosageFormat::Mach
                                               : format == "--dosage-mach-gz" ? cli::DosageFormat::MachGz
                                                                              : cli::DosageFormat::Beagle;
            check(result.command_.dosage_.format_ == expected, action + format + " format");
        }
    }

    const cli::DataParseResult dosage_filters = expect_ok(
        "dosage filters",
        extend(dosage(files, "make-bed"), {"--imput-rsq", "0.6", "--update-imput-rsq",
                                           path_text(files.rsq_), "--extract-snp", "rs1"}));
    check(dosage_filters.command_.dosage_.imput_rsq_ == 0.6, "imput-rsq mapping");
    check(dosage_filters.command_.dosage_.update_imput_rsq_file_ == path_text(files.rsq_),
          "update-imput-rsq mapping");
    check(dosage_filters.command_.region_.extract_snp_ == "rs1", "dosage single SNP");

    for (const std::string method : {"raw", "nomiss", "std"}) {
        const cli::DataParseResult legacy = expect_ok(
            "recode " + method, extend(bfile("recode"), {"--method", method}));
        const cli::DataParseResult transposed = expect_ok(
            "transposed " + method, extend(bfile("recode-transposed"), {"--method", method}));
        const cli::DataRecodeMethod expected = method == "raw"      ? cli::DataRecodeMethod::Raw
                                               : method == "nomiss" ? cli::DataRecodeMethod::Nomiss
                                                                    : cli::DataRecodeMethod::Std;
        check(legacy.command_.recode_method_ == expected, "recode method mapping " + method);
        check(transposed.command_.recode_method_ == expected, "transposed method mapping " + method);
    }

    const cli::DataParseResult raw_explicit = expect_ok(
        "raw explicit", extend(raw(files), {"--gencall", "0.85", "--threads", "4"}));
    check(raw_explicit.command_.gencall_ == 0.85, "raw explicit gencall");
    check(raw_explicit.command_.runtime_.threads_ == 4, "raw explicit threads");
}

void check_regions() {
    cli::DataParseResult result = expect_ok("extract-snp", extend(bfile("freq-v1"), {"--extract-snp", "rs1"}));
    check(result.command_.region_.extract_snp_ == "rs1", "extract-snp mapping");
    result = expect_ok("exclude-snp", extend(bfile("recode"), {"--exclude-snp", "rs2"}));
    check(result.command_.region_.exclude_snp_ == "rs2", "exclude-snp mapping");
    result = expect_ok("extract-region-snp",
                       extend(bfile("freq-v1"), {"--extract-region-snp", "rs1", "25"}));
    check(result.command_.region_.extract_region_snp_ == "rs1" &&
              result.command_.region_.extract_region_snp_kb_ == 25,
          "extract-region-snp mapping");
    result = expect_ok("exclude-region-snp",
                       extend(bfile("recode"), {"--exclude-region-snp", "rs2", "30"}));
    check(result.command_.region_.exclude_region_snp_ == "rs2" &&
              result.command_.region_.exclude_region_snp_kb_ == 30,
          "exclude-region-snp mapping");
    result = expect_ok("extract-region-bp",
                       extend(bfile("make-bed"), {"--chr", "2", "--extract-region-bp", "2", "1000", "35"}));
    check(result.command_.region_.extract_region_chr_ == 2 &&
              result.command_.region_.extract_region_bp_ == 1000 &&
              result.command_.region_.extract_region_kb_ == 35,
          "extract-region-bp mapping");
    result = expect_ok("exclude-region-bp",
                       extend(bfile("freq-v1"), {"--exclude-region-bp", "3", "2000", "40"}));
    check(result.command_.region_.exclude_region_chr_ == 3 &&
              result.command_.region_.exclude_region_bp_ == 2000 &&
              result.command_.region_.exclude_region_kb_ == 40,
          "exclude-region-bp mapping");
    result = expect_ok("combined regions",
                       extend(bfile("recode"), {"--extract-region-snp", "rs1", "25",
                                                "--exclude-region-bp", "2", "1000", "25"}));
    check(result.command_.region_.extract_region_snp_kb_ == 25 &&
              result.command_.region_.exclude_region_kb_ == 25,
          "combined equal windows");

    // The loader keeps one window per side, as the legacy option parser does:
    // a window named on one side must not widen the other side's single-SNP
    // spelling.
    result = expect_ok("exclude-side window",
                       extend(bfile("freq-v1"), {"--extract-snp", "rs1", "--exclude-region-snp", "rs2", "25"}));
    cli::SharedLoaderOptions exclude_side;
    cli::apply_next_regions(result.command_.region_, exclude_side);
    check(exclude_side.extract_snp_name_ == "rs1" && exclude_side.extract_region_wind_ == 0 &&
              exclude_side.exclude_snp_name_ == "rs2" && exclude_side.exclude_region_wind_ == 25000,
          "an exclude-side window leaves the extract side windowless");
    result = expect_ok("extract-side window",
                       extend(bfile("recode"), {"--extract-region-snp", "rs1", "30", "--exclude-snp", "rs2"}));
    cli::SharedLoaderOptions extract_side;
    cli::apply_next_regions(result.command_.region_, extract_side);
    check(extract_side.extract_region_wind_ == 30000 && extract_side.exclude_snp_name_ == "rs2" &&
              extract_side.exclude_region_wind_ == 0,
          "an extract-side window leaves the exclude side windowless");
    result = expect_ok("bp windows on both sides",
                       extend(bfile("recode"), {"--extract-region-bp", "1", "1000", "25",
                                                "--exclude-region-bp", "2", "2000", "25"}));
    cli::SharedLoaderOptions bp_sides;
    cli::apply_next_regions(result.command_.region_, bp_sides);
    check(bp_sides.extract_region_wind_ == 25000 && bp_sides.exclude_region_wind_ == 25000,
          "a bp window reaches its own side");
}

void check_real_errors(const TempFiles& files) {
    for (const std::string& flag : {"--maf", "--max-maf", "--geno"}) {
        for (const std::string value : {"nan", "inf", "-inf"}) {
            expect_usage_error(flag + value, extend(bfile("freq"), {flag, value}));
        }
    }
    for (const std::string value : {"nan", "inf", "-inf"}) {
        expect_usage_error("imput" + value, extend(dosage(files, "make-bed"), {"--imput-rsq", value}));
        expect_usage_error("gencall" + value, extend(raw(files), {"--gencall", value}));
    }
    for (const std::string value : {"-0.1", "0.6"}) {
        expect_usage_error("maf range" + value, extend(bfile("freq"), {"--maf", value}));
    }
    for (const std::string value : {"-0.1", "1.1"}) {
        expect_usage_error("geno range" + value, extend(bfile("freq"), {"--geno", value}));
    }
    for (const std::string value : {"0", "0.6", "-0.1"}) {
        expect_usage_error("max-maf range" + value, extend(bfile("freq"), {"--max-maf", value}));
    }
    for (const std::string value : {"-0.1", "1.1"}) {
        expect_usage_error("imput range" + value, extend(dosage(files, "make-bed"), {"--imput-rsq", value}));
        expect_usage_error("gencall range" + value, extend(raw(files), {"--gencall", value}));
    }
}

void check_conflicts(const TempFiles& files) {
    expect_usage_error("no action", {"data"});
    expect_usage_error("unknown action", {"data", "explode"});
    expect_usage_error("missing out", {"data", "freq", "--bfile", "input"});
    expect_usage_error("missing input", {"data", "freq", "--out", "out"});
    expect_usage_error("two inputs", {"data", "freq", "--bfile", "one", "--mbfile", "two", "--out", "out"});
    expect_usage_error("multiple actions", {"data", "freq", "recode", "--bfile", "input", "--out", "out"});
    expect_usage_error("raw missing summary", {"data", "raw-illumina", path_text(files.raw_list_), "--out", "out"});
    expect_usage_error("raw missing files", {"data", "raw-illumina", "--out", "out"});
    expect_usage_error("raw extra positional", extend(raw(files), {"extra"}));
    expect_usage_error("raw missing input file",
                       {"data", "raw-illumina", "missing.list", path_text(files.raw_summary_), "--out", "out"});
    expect_usage_error("bad method", extend(bfile("recode"), {"--method", "other"}));
    expect_usage_error("method missing", extend(bfile("recode"), {"--method"}));

    expect_usage_error("chr zero", extend(bfile("freq"), {"--chr", "0"}));
    expect_usage_error("chr high", extend(bfile("freq"), {"--chr", "101"}));
    expect_usage_error("chr three", extend(bfile("freq"), {"--chr", "1", "2", "3"}));
    expect_usage_error("v2 dynamic chr range",
                       extend(bfile("freq"), {"--autosome-num", "3", "--chr", "8"}));
    expect_usage_error("make-bed v2 dynamic chr range",
                       extend(bfile("make-bed"), {"--autosome-num", "3", "--chr", "8"}));
    expect_ok("v2 dynamic chr upper boundary",
              extend(bfile("freq"), {"--autosome-num", "3", "--chr", "7"}));
    expect_usage_error("legacy dynamic chr range prevalidation",
                       extend(bfile("freq-v1"), {"--autosome-num", "3", "--chr", "8"}));
    expect_usage_error("make-bed legacy dynamic chr range prevalidation",
                       extend(bfile("make-bed"), {"--autosome-num", "3", "--chr", "8",
                                                  "--extract-snp", "rs1"}));
    expect_usage_error("legacy chr range", extend(bfile("freq-v1"), {"--chr", "1", "2"}));
    expect_usage_error("autosome-num zero", extend(bfile("freq"), {"--autosome-num", "0"}));
    expect_usage_error("autosome-num high", extend(bfile("freq"), {"--autosome-num", "101"}));
    expect_usage_error("threads zero", extend(bfile("freq"), {"--threads", "0"}));
    expect_usage_error("threads high", extend(bfile("freq"), {"--threads", "1001"}));

    expect_usage_error("plink imput", extend(bfile("make-bed"), {"--imput-rsq", "0.5"}));
    expect_usage_error("plink update imput",
                       extend(bfile("freq-v1"), {"--update-imput-rsq", path_text(files.rsq_)}));
    expect_usage_error("dosage chr", extend(dosage(files, "make-bed"), {"--chr", "1"}));
    expect_usage_error("dosage autosome", extend(dosage(files, "recode"), {"--autosome"}));
    expect_usage_error("dosage std", extend(dosage(files, "recode"), {"--method", "std"}));
    for (const std::string flag : {"--extract-region-snp", "--exclude-region-snp"}) {
        expect_usage_error("dosage region" + flag, extend(dosage(files, "freq-v1"), {flag, "rs1", "2"}));
    }
    for (const std::string flag : {"--extract-region-bp", "--exclude-region-bp"}) {
        expect_usage_error("dosage bp" + flag, extend(dosage(files, "make-bed"), {flag, "1", "100", "2"}));
    }
    // Single-file BGEN make-bed uses the v2 converter, which has no region
    // filters and no GenotypeData path to apply them.
    const std::vector<std::string> bgen_make_bed = {
        "data", "make-bed", "--bgen", path_text(files.bgen_), "--sample", path_text(files.sample_),
        "--out", "out"};
    for (const auto& [flag, values] :
         std::vector<std::pair<std::string, std::vector<std::string>>>{
             {"--extract-snp", {"rs1"}}, {"--exclude-snp", {"rs1"}}, {"--extract-region-snp", {"rs1", "2"}}, {"--exclude-region-snp", {"rs1", "2"}}, {"--extract-region-bp", {"1", "100", "2"}}, {"--exclude-region-bp", {"1", "100", "2"}}}) {
        std::vector<std::string> extra = {flag};
        extra.insert(extra.end(), values.begin(), values.end());
        expect_usage_error("bgen make-bed " + flag, extend(bgen_make_bed, extra));
    }
    const cli::DataParseResult bgen_region = parse(extend(bgen_make_bed, {"--extract-snp", "rs1"}));
    check(!bgen_region.should_run_ &&
              bgen_region.error_message_ == "--extract-snp is not valid with BGEN input on make-bed",
          "bgen make-bed --extract-snp message: " + bgen_region.error_message_);
    expect_ok("bgen make-bed without filters", bgen_make_bed);
    expect_usage_error("dosage missing info", {"data", "make-bed", "--dosage-mach", path_text(files.dose_), "--out", "out"});
    expect_usage_error("dosage missing file",
                       {"data", "make-bed", "--dosage-mach", "missing.dose", path_text(files.info_), "--out", "out"});

    for (const std::string action : {"freq-x", "sum-geno-x"}) {
        expect_usage_error(action + " chr", extend(bfile(action), {"--chr", "23"}));
        expect_usage_error(action + " autosome", extend(bfile(action), {"--autosome"}));
    }

    expect_usage_error("extract single region conflict",
                       extend(bfile("freq-v1"), {"--extract-snp", "rs1", "--extract-region-snp", "rs1", "2"}));
    expect_usage_error("exclude single region conflict",
                       extend(bfile("recode"), {"--exclude-snp", "rs1", "--exclude-region-snp", "rs1", "2"}));
    expect_usage_error("region mismatch",
                       extend(bfile("freq-v1"), {"--extract-region-snp", "rs1", "2",
                                                 "--exclude-region-bp", "1", "100", "3"}));
    expect_usage_error("region snp window zero",
                       extend(bfile("freq-v1"), {"--extract-region-snp", "rs1", "0"}));
    expect_usage_error("region snp window high",
                       extend(bfile("freq-v1"), {"--extract-region-snp", "rs1", "100001"}));
    expect_usage_error("region snp window invalid",
                       extend(bfile("freq-v1"), {"--extract-region-snp", "rs1", "abc"}));
    expect_usage_error("region bp chr zero",
                       extend(bfile("freq-v1"), {"--extract-region-bp", "0", "100", "2"}));
    expect_usage_error("region bp chr high",
                       extend(bfile("freq-v1"), {"--exclude-region-bp", "101", "100", "2"}));
    expect_usage_error("region bp window high",
                       extend(bfile("freq-v1"), {"--extract-region-bp", "1", "100", "100001"}));
    expect_usage_error("region bp nonnumeric",
                       extend(bfile("freq-v1"), {"--extract-region-bp", "1", "abc", "2"}));
    expect_usage_error("make-bed range and region",
                       extend(bfile("make-bed"), {"--chr", "1", "2", "--extract-region-bp", "1", "100", "2"}));
    expect_usage_error("make-bed range and single",
                       extend(bfile("make-bed"), {"--chr", "1", "2", "--extract-snp", "rs1"}));
    expect_usage_error("mbfile bim override",
                       {"data", "freq", "--mbfile", "files.list", "--out", "out",
                        "--bim", path_text(files.ref_allele_)});
    expect_usage_error("mbfile fam override",
                       {"data", "make-bed", "--mbfile", "files.list", "--out", "out",
                        "--fam", path_text(files.keep_)});
    expect_usage_error("dosage pheno",
                       extend(dosage(files, "make-bed"), {"--pheno", path_text(files.freq_)}));
    expect_usage_error("region fam override",
                       extend(bfile("make-bed"), {"--extract-snp", "rs1", "--fam",
                                                  path_text(files.keep_)}));
    expect_usage_error("mpheno without pheno", extend(bfile("freq"), {"--mpheno", "2"}));
    expect_usage_error("mpheno zero",
                       extend(bfile("freq"), {"--pheno", path_text(files.freq_), "--mpheno", "0"}));
    expect_usage_error("legacy pheno",
                       extend(bfile("freq-v1"), {"--pheno", path_text(files.freq_)}));
    expect_usage_error("legacy bim",
                       extend(bfile("recode"), {"--bim", path_text(files.ref_allele_)}));
    expect_usage_error("missing bim", extend(bfile("freq"), {"--bim", "missing.bim"}));

    expect_usage_error("freq region", extend(bfile("freq"), {"--extract-snp", "rs1"}));
    expect_usage_error("transposed region", extend(bfile("recode-transposed"), {"--exclude-snp", "rs1"}));
    expect_usage_error("freq dosage", dosage(files, "freq"));
    expect_usage_error("freq-x dosage", dosage(files, "freq-x"));
    expect_usage_error("transposed dosage", dosage(files, "recode-transposed"));
    expect_usage_error("sum geno", extend(bfile("sum-geno-x"), {"--geno", "0.8"}));
    expect_usage_error("raw bfile", extend(raw(files), {"--bfile", "input"}));
}

void check_legacy_rejections() {
    const std::vector<std::pair<std::string, std::vector<std::string>>> rejected = {
        {"--make-bed", {}},
        {"--freq", {}},
        {"--freq-v1", {}},
        {"--freqx", {}},
        {"--recode", {}},
        {"--recode-nomiss", {}},
        {"--recode-std", {}},
        {"--recodet", {"raw"}},
        {"--raw-files", {"files.txt"}},
        {"--ssq", {}},
        {"--bfile2", {"input2"}},
        {"--dosage", {}},
        {"--no-marker", {}},
        {"--save-pheno", {}},
    };
    for (const auto& [flag, values] : rejected) {
        std::vector<std::string> extra = {flag};
        extra.insert(extra.end(), values.begin(), values.end());
        expect_usage_error("legacy rejection " + flag, extend(bfile("freq-v1"), extra));
    }
}

void check_help() {
    const cli::DataParseResult root = parse({"data", "--help"});
    check(!root.should_run_ && root.exit_code_ == 0, "root help exit 0");
    check(!root.help_text_.empty(), "root help text");
    for (const std::string action : {"make-bed", "freq", "freq-v1", "freq-x", "recode",
                                     "recode-transposed", "sum-geno-x", "raw-illumina"}) {
        check(root.help_text_.find(action) != std::string::npos, "root help mentions " + action);
        const cli::DataParseResult help = parse({"data", action, "--help"});
        check(!help.should_run_ && help.exit_code_ == 0, action + " help exit 0");
        check(!help.help_text_.empty(), action + " help text");
    }
    const cli::DataParseResult raw_help = parse({"data", "raw-illumina", "--gencall", "nan", "--help"});
    check(!raw_help.should_run_ && raw_help.exit_code_ == 0, "raw help wins over invalid values");
    const cli::DataParseResult short_help = parse({"data", "freq", "-h"});
    check(!short_help.should_run_ && short_help.exit_code_ == 0, "short help exit 0");
}

} // namespace

int main() {
    TempFiles files;
    check_defaults(files);
    check_shared_mapping(files);
    check_sources_and_methods(files);
    check_regions();
    check_real_errors(files);
    check_conflicts(files);
    check_legacy_rejections();
    check_help();

    if (failures != 0) {
        std::cerr << failures << " data CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "data CLI parser checks passed" << std::endl;
    return 0;
}
