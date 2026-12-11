#include "cli/PopulationCli.h"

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

cli::PopulationParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_population_command(static_cast<int>(argv.size()), argv.data());
}

struct TempFiles {
    std::filesystem::path directory_ = "population_cli_test_files";
    std::filesystem::path ancestral_;
    std::filesystem::path subpopulation_;
    std::filesystem::path list_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;
    std::filesystem::path extract_;
    std::filesystem::path exclude_;
    std::filesystem::path ref_allele_;
    std::filesystem::path freq_;
    std::filesystem::path dose_;
    std::filesystem::path info_;
    std::filesystem::path rsq_;

    TempFiles() {
        std::filesystem::create_directories(directory_);
        ancestral_ = write("ancestral.txt", "rs1 A\n");
        subpopulation_ = write("subpopu.txt", "F1 I1 A\nF1 I2 B\n");
        list_ = write("pcadjust.txt", "target.ma\npc.ma\n");
        keep_ = write("keep.txt", "F1 I1\n");
        remove_ = write("remove.txt", "F1 I2\n");
        extract_ = write("extract.txt", "rs1\n");
        exclude_ = write("exclude.txt", "rs2\n");
        ref_allele_ = write("ref.txt", "rs1 A\n");
        freq_ = write("freq.txt", "rs1 0.3\n");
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

std::string text(const std::filesystem::path& path) {
    return path.string();
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::PopulationParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly runnable");
    check(result.exit_code_ == 2, label + ": expected exit 2");
    check(!result.error_message_.empty(), label + ": empty error");
    check(result.help_text_.empty(), label + ": unexpected help");
}

std::vector<std::string> extend(std::vector<std::string> base, const std::vector<std::string>& extra) {
    base.insert(base.end(), extra.begin(), extra.end());
    return base;
}

void check_population(const TempFiles& files) {
    const cli::PopulationParseResult paa =
        parse({"paa", text(files.ancestral_), "--bfile", "data", "--out", "paa-out"});
    check(paa.should_run_, "paa defaults: " + paa.error_message_);
    check(paa.command_.action_ == cli::PopulationAction::Paa, "paa action");
    check(paa.command_.ancestral_allele_file_ == text(files.ancestral_), "paa positional");
    check(paa.command_.runtime_.threads_ == 0, "paa default threads");

    const cli::PopulationParseResult ibc = parse({"ibc", "--bfile", "data", "--out", "ibc-out"});
    check(ibc.should_run_ && ibc.command_.action_ == cli::PopulationAction::Ibc, "ibc action");
    check(!ibc.command_.include_all_, "ibc default excludes extra estimators");
    const cli::PopulationParseResult ibc_all =
        parse({"ibc", "--all", "--bfile", "data", "--out", "ibc-all-out"});
    check(ibc_all.should_run_ && ibc_all.command_.include_all_, "ibc --all");

    const cli::PopulationParseResult fst =
        parse({"fst", "--sub-popu", text(files.subpopulation_), "--bfile", "data", "--out", "fst-out"});
    check(fst.should_run_ && fst.command_.action_ == cli::PopulationAction::Fst, "fst action");
    check(fst.command_.subpopulation_file_ == text(files.subpopulation_), "fst subpopulation");

    const cli::PopulationParseResult fst_canonical =
        parse({"fst", "--subpopulation-file", text(files.subpopulation_), "--bfile", "data",
               "--out", "fst-out"});
    check(fst_canonical.should_run_, "fst canonical subpopulation: " + fst_canonical.error_message_);
    check(fst_canonical.command_.subpopulation_file_ == text(files.subpopulation_),
          "fst canonical subpopulation value");

    const std::filesystem::path config = files.directory_ / "fst_config.ini";
    {
        std::ofstream stream(config);
        stream << "subpopulation-file = " << text(files.subpopulation_) << "\n"
               << "bfile = data\nout = fst_config_out\n";
    }
    const cli::PopulationParseResult fst_config = parse({"fst", "--config", text(config)});
    check(fst_config.should_run_, "fst config: " + fst_config.error_message_);
    check(fst_config.command_.subpopulation_file_ == text(files.subpopulation_),
          "fst config: subpopulation");
    check(fst_config.command_.runtime_.out_ == "fst_config_out", "fst config: out");
}

void check_pc(const TempFiles& files) {
    const cli::PopulationParseResult load =
        parse({"pc", "load", "pcs", "--bfile", "data", "--out", "load-out"});
    check(load.should_run_, "pc load defaults: " + load.error_message_);
    check(load.command_.action_ == cli::PopulationAction::PcLoad, "pc load action");
    check(load.command_.pc_file_ == "pcs", "pc load positional");

    const cli::PopulationParseResult project =
        parse({"pc", "project", "weights", "3", "--bfile", "data", "--out", "project-out"});
    check(project.should_run_, "pc project: " + project.error_message_);
    check(project.command_.action_ == cli::PopulationAction::PcProject, "pc project action");
    check(project.command_.project_file_ == "weights" && project.command_.project_n_ == 3,
          "pc project positionals");

    const cli::PopulationParseResult adjust =
        parse({"gwas-adj-pc", "pcs", text(files.list_), "--bfile", "data", "--out", "adjust-out"});
    check(adjust.should_run_, "PC adjust defaults: " + adjust.error_message_);
    check(adjust.command_.action_ == cli::PopulationAction::GwasAdjustPc, "PC adjust action");
    check(adjust.command_.pc_file_ == "pcs" && adjust.command_.list_file_ == text(files.list_),
          "PC adjust positionals");
    check(adjust.command_.window_kb_ == 10000, "PC adjust default window");
}

void check_explicit_shared(const TempFiles& files) {
    const cli::PopulationParseResult result = parse(
        {"pc", "project", "weights", "2", "--mbfile", "files.list", "--out", "out", "--window-kb", "50",
         "--keep", text(files.keep_), "--remove", text(files.remove_), "--extract", text(files.extract_),
         "--exclude", text(files.exclude_), "--chr", "5", "--autosome", "--maf", "0.05", "--max-maf", "0.4",
         "--update-ref-allele", text(files.ref_allele_), "--update-freq", text(files.freq_), "--threads", "4"});
    check(!result.should_run_, "pc project rejects an unknown option instead of silently accepting it");
    const cli::PopulationParseResult adjust = parse(
        {"gwas-adj-pc", "pcs", text(files.list_), "--mbfile", "files.list", "--out", "out", "--window-kb", "50",
         "--keep", text(files.keep_), "--remove", text(files.remove_), "--extract", text(files.extract_),
         "--exclude", text(files.exclude_), "--chr", "5", "--autosome", "--maf", "0.05", "--max-maf", "0.4",
         "--update-ref-allele", text(files.ref_allele_), "--update-freq", text(files.freq_), "--threads", "4"});
    if (!check(adjust.should_run_, "explicit shared mapping: " + adjust.error_message_)) return;
    const cli::PopulationCommand& command = adjust.command_;
    check(command.window_kb_ == 50, "explicit PC-adjust window");
    check(command.input_.mbfile_ == "files.list", "mbfile");
    check(command.input_.keep_file_ == text(files.keep_), "keep");
    check(command.input_.remove_file_ == text(files.remove_), "remove");
    check(command.input_.extract_file_ == text(files.extract_), "extract");
    check(command.input_.exclude_file_ == text(files.exclude_), "exclude");
    check(command.input_.chr_ == 5 && command.input_.autosome_, "chromosome filters");
    check(command.input_.maf_ == 0.05 && command.input_.max_maf_ == 0.4, "frequency filters");
    check(command.input_.update_ref_allele_file_ == text(files.ref_allele_), "reference alleles");
    check(command.input_.update_freq_file_ == text(files.freq_), "frequency update");
    check(command.runtime_.threads_ == 4, "threads");
}

void check_usage_errors(const TempFiles& files) {
    const std::vector<std::string> paa = {"paa", text(files.ancestral_), "--bfile", "data"};
    const std::vector<std::string> ibc = {"ibc", "--bfile", "data"};
    const std::vector<std::string> fst = {"fst", "--bfile", "data", "--sub-popu", text(files.subpopulation_)};
    const std::vector<std::string> load = {"pc", "load", "pcs", "--bfile", "data"};
    const std::vector<std::string> project = {"pc", "project", "weights", "2", "--bfile", "data"};
    const std::vector<std::string> adjust = {"gwas-adj-pc", "pcs", text(files.list_), "--bfile", "data"};
    expect_usage_error("paa missing out", paa);
    expect_usage_error("ibc missing out", ibc);
    expect_usage_error("fst missing out", fst);
    expect_usage_error("load missing out", load);
    expect_usage_error("project missing out", project);
    expect_usage_error("adjust missing out", adjust);
    expect_usage_error("paa missing positional", {"paa", "--bfile", "data", "--out", "out"});
    expect_usage_error("no input", {"ibc", "--out", "out"});
    expect_usage_error("both inputs", {"ibc", "--bfile", "data", "--mbfile", "list", "--out", "out"});
    expect_usage_error("fst missing subpopulations", {"fst", "--bfile", "data", "--out", "out"});
    expect_usage_error("pc missing action", {"pc", "--bfile", "data", "--out", "out"});
    expect_usage_error("pc unknown action", {"pc", "adjust", "pcs", "--bfile", "data", "--out", "out"});
    expect_usage_error("project missing count", {"pc", "project", "weights", "--bfile", "data", "--out", "out"});
    expect_usage_error("project positional zero count",
                       {"pc", "project", "weights", "0", "--bfile", "data", "--out", "out"});
    expect_usage_error("project large count",
                       {"pc", "project", "weights", "1001", "--bfile", "data", "--out", "out"});
    expect_usage_error("negative adjust window", extend(adjust, {"--out", "out", "--window-kb", "-1"}));
    expect_usage_error("threads zero", extend(ibc, {"--out", "out", "--threads", "0"}));
    expect_usage_error("legacy trigger rejected", extend(ibc, {"--out", "out", "--ibc-all"}));
    expect_usage_error("wrong action option", extend(load, {"--out", "out", "--all"}));
    expect_usage_error("extra positional", extend(ibc, {"--out", "out", "junk"}));
    expect_usage_error("unknown family", {"population", "--bfile", "data", "--out", "out"});
}

void check_non_finite(const TempFiles& files) {
    const std::vector<std::string> ibc = {"ibc", "--bfile", "data", "--out", "out"};
    const std::vector<std::string> load = {"pc", "load", "pcs", "--bfile", "data", "--out", "out"};
    const std::vector<std::string> adjust = {"gwas-adj-pc", "pcs", text(files.list_), "--bfile", "data", "--out", "out"};
    for (const std::string& value : {"nan", "inf", "-inf"}) {
        expect_usage_error("maf " + value, extend(ibc, {"--maf", value}));
        expect_usage_error("max maf " + value, extend(load, {"--max-maf", value}));
        expect_usage_error("adjust max maf " + value, extend(adjust, {"--max-maf", value}));
    }
    expect_usage_error("maf above max maf", extend(load, {"--maf", "0.4", "--max-maf", "0.2"}));
    expect_usage_error("max maf above half", extend(adjust, {"--max-maf", "0.6"}));
}

void check_region_filters(const TempFiles& files) {
    const cli::PopulationParseResult adjust = parse(
        {"gwas-adj-pc", "pcs", text(files.list_), "--bfile", "data", "--out", "out",
         "--extract-snp", "rs1", "--exclude-region-snp", "rs2", "25", "--extract-region-bp", "2",
         "1000", "25", "--exclude-region-bp", "3", "2000", "25"});
    if (check(adjust.should_run_, "regions adjust: " + adjust.error_message_)) {
        const cli::RegionFilterOptions& region = adjust.command_.region_;
        check(region.extract_snp_ == "rs1", "regions adjust: extract-snp");
        check(region.exclude_region_snp_ == "rs2" && region.exclude_region_snp_kb_ == 25,
              "regions adjust: exclude-region-snp keeps kb");
        check(region.extract_region_chr_ == 2 && region.extract_region_bp_ == 1000 &&
                  region.extract_region_kb_ == 25,
              "regions adjust: extract-region-bp keeps bp and kb");
        check(region.exclude_region_chr_ == 3 && region.exclude_region_bp_ == 2000 &&
                  region.exclude_region_kb_ == 25,
              "regions adjust: exclude-region-bp keeps bp and kb");
    }
    for (const std::vector<std::string>& arguments : std::vector<std::vector<std::string>>{
             {"paa", text(files.ancestral_), "--bfile", "data", "--out", "out", "--extract-snp", "rs1"},
             {"ibc", "--bfile", "data", "--out", "out", "--exclude-snp", "rs2"},
             {"fst", "--sub-popu", text(files.subpopulation_), "--bfile", "data", "--out", "out",
              "--extract-region-snp", "rs1", "50"},
             {"pc", "load", "pcs", "--bfile", "data", "--out", "out", "--extract-region-bp", "1", "100", "2"},
             {"pc", "project", "weights", "2", "--bfile", "data", "--out", "out",
              "--exclude-region-bp", "1", "100", "2"}}) {
        const cli::PopulationParseResult result = parse(arguments);
        check(result.should_run_, "regions action: parse failed: " + result.error_message_);
    }

    const std::vector<std::string> ibc = {"ibc", "--bfile", "data", "--out", "out"};
    expect_usage_error("regions extract conflict",
                       extend(ibc, {"--extract-snp", "rs1", "--extract-region-snp", "rs1", "2"}));
    expect_usage_error("regions exclude conflict",
                       extend(ibc, {"--exclude-snp", "rs1", "--exclude-region-snp", "rs1", "2"}));
    expect_usage_error("regions window zero", extend(ibc, {"--extract-region-snp", "rs1", "0"}));
    expect_usage_error("regions window high", extend(ibc, {"--extract-region-snp", "rs1", "100001"}));
    expect_usage_error("regions window not integer", extend(ibc, {"--extract-region-snp", "rs1", "abc"}));
    expect_usage_error("regions chromosome zero", extend(ibc, {"--extract-region-bp", "0", "100", "2"}));
    expect_usage_error("regions chromosome high", extend(ibc, {"--exclude-region-bp", "101", "100", "2"}));
    expect_usage_error("regions window mismatch",
                       extend(ibc, {"--extract-region-snp", "rs1", "2",
                                    "--exclude-region-bp", "1", "100", "3"}));

    const std::vector<std::string> fst_dosage = {
        "fst", "--sub-popu", text(files.subpopulation_), "--dosage-mach", text(files.dose_),
        text(files.info_), "--out", "out"};
    for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp"}) {
        expect_usage_error("regions dosage " + flag, extend(fst_dosage, {flag, "rs1", "2"}));
    }
    for (const std::string& flag : {"--extract-region-bp", "--exclude-region-bp"}) {
        expect_usage_error("regions dosage " + flag, extend(fst_dosage, {flag, "1", "100", "2"}));
    }
    const cli::PopulationParseResult dosage_snp = parse(extend(fst_dosage, {"--extract-snp", "rs1"}));
    check(dosage_snp.should_run_ && dosage_snp.command_.region_.extract_snp_ == "rs1",
          "regions dosage: the single-SNP pair stays available");

    // Shared dosage rules: quality options need a dosage source, and the
    // chromosome filters are inactive for one.
    expect_usage_error("fst imput-rsq without dosage",
                       {"fst", "--sub-popu", text(files.subpopulation_), "--bfile", "data", "--out", "out",
                        "--imput-rsq", "0.8"});
    expect_usage_error("fst update-imput-rsq without dosage",
                       {"fst", "--sub-popu", text(files.subpopulation_), "--bfile", "data", "--out", "out",
                        "--update-imput-rsq", text(files.rsq_)});
    expect_usage_error("fst dosage with chr", extend(fst_dosage, {"--chr", "1"}));
    expect_usage_error("fst dosage with autosome", extend(fst_dosage, {"--autosome"}));
}

void check_help(const TempFiles& files) {
    for (const std::string& family : {"paa", "ibc", "fst", "pc", "gwas-adj-pc"}) {
        const cli::PopulationParseResult result = parse({family, "--help"});
        check(!result.should_run_ && result.exit_code_ == 0, family + " help exit 0");
        check(!result.help_text_.empty(), family + " help text");
    }
    for (const std::string& action : {"load", "project"}) {
        const cli::PopulationParseResult result = parse({"pc", action, "--help"});
        check(!result.should_run_ && result.exit_code_ == 0, "pc " + action + " help exit 0");
        check(result.help_text_.find("--bfile") != std::string::npos, "pc action help has shared input");
    }
}

} // namespace

int main() {
    TempFiles files;
    check_population(files);
    check_pc(files);
    check_explicit_shared(files);
    check_usage_errors(files);
    check_non_finite(files);
    check_region_filters(files);
    check_help(files);
    if (failures != 0) {
        std::cerr << failures << " population CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "population/PC CLI parser checks passed" << std::endl;
    return 0;
}
