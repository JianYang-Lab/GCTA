// Parser unit tests for the migration-period `next mlma` command tree. The
// tests only exercise cli::parse_mlma_command: every usage error must come
// back as exit code 2 without touching the logger, and help must come back as
// exit code 0, both before any data file is read.

#include "cli/MlmaCli.h"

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

cli::MlmaParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_mlma_command(static_cast<int>(argv.size()), argv.data());
}

// The ExistingFile validators need real files; they live in a directory under
// the ctest working directory (unique per build) and are removed when the
// guard goes out of scope.
struct TempFiles {
    std::filesystem::path directory_;
    std::filesystem::path pheno_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;
    std::filesystem::path covar_;
    std::filesystem::path qcovar_;
    std::filesystem::path dose_;
    std::filesystem::path info_;
    std::filesystem::path rsq_;

    TempFiles() : directory_(std::filesystem::path("mlma_cli_test_files")) {
        std::filesystem::create_directories(directory_);
        pheno_ = write("pheno.txt", "F1 I1 0.5\n");
        keep_ = write("keep.txt", "F1 I1\n");
        remove_ = write("remove.txt", "F1 I2\n");
        covar_ = write("covar.txt", "F1 I1 1\n");
        qcovar_ = write("qcovar.txt", "F1 I1 0.5\n");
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

// The default arguments reference the phenotype file created by TempFiles;
// the guard is constructed before any parse call, so the path is valid.
std::string pheno_text;

std::vector<std::string> base_arguments() {
    return {"mlma", "model", "--bfile", "data", "--pheno", pheno_text, "--out", "out"};
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::MlmaParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

void check_defaults() {
    const cli::MlmaParseResult result = parse(base_arguments());
    if (!check(result.should_run_, "defaults: parse unexpectedly failed: " + result.error_message_)) return;
    const cli::MlmaCommand& command = result.command_;
    check(command.action_ == cli::MlmaAction::Model, "defaults: wrong action");
    // The genotype input side.
    check(command.input_.bfile_ == "data", "defaults: bfile");
    check(command.input_.mbfile_.empty(), "defaults: mbfile unset");
    check(command.input_.keep_file_.empty() && command.input_.remove_file_.empty(),
          "defaults: keep/remove unset");
    check(command.input_.extract_file_.empty() && command.input_.exclude_file_.empty(),
          "defaults: extract/exclude unset");
    check(command.input_.chr_ == 0, "defaults: chr unset");
    check(!command.input_.autosome_, "defaults: autosome unset");
    check(command.input_.maf_ == 0.0 && command.input_.max_maf_ == 0.0, "defaults: maf filters unset");
    check(command.input_.update_ref_allele_file_.empty() && command.input_.update_freq_file_.empty(),
          "defaults: update files unset");
    check(command.input_.update_sex_file_.empty(), "defaults: update-sex unset");
    // The GRM input side: optional, so the defaults mean "construct it".
    check(command.grm_.grm_file_.empty(), "defaults: no GRM input");
    check(!command.grm_.multi_grm_, "defaults: no multi-GRM input");
    check(command.grm_.input_binary_, "defaults: binary GRM format");
    check(command.grm_.cutoff_ == -2.0, "defaults: grm-cutoff unset");
    check(command.grm_.adjustment_factor_ == -2.0, "defaults: grm-adj unset");
    check(command.grm_.dosage_compensation_ == -2, "defaults: dc unset");
    check(command.grm_.sex_file_.empty(), "defaults: grm update-sex unset");
    check(command.grm_.keep_file_.empty() && command.grm_.remove_file_.empty(),
          "defaults: grm keep/remove untouched");
    // The phenotype side.
    check(command.pheno_.phenotype_file_ == pheno_text, "defaults: pheno");
    check(command.pheno_.selected_trait_ == 1, "defaults: trait column 1");
    check(command.pheno_.quantitative_covariate_file_.empty(), "defaults: qcovar unset");
    check(command.pheno_.covariate_file_.empty(), "defaults: covar unset");
    // The solver side: the scientific defaults of MLMAWorkflow::Options.
    check(command.solver_.algorithm_ == 0, "defaults: AI-REML algorithm");
    check(command.solver_.max_iterations_ == 100, "defaults: maxit 100");
    check(command.solver_.prior_proportions_.empty(), "defaults: priors unset");
    check(command.solver_.prior_variances_.empty(), "defaults: priors-var unset");
    check(!command.solver_.fixed_variance_, "defaults: fixed-var unset");
    check(!command.solver_.no_constraint_, "defaults: constraint on");
    check(command.solver_.inversion_method_ == 0, "defaults: LLT inversion");
    check(command.solver_.diagonal_adjustment_ == 0, "defaults: no diagonal adjustment");
    check(command.solver_.diagonal_multiplier_ == 0.01, "defaults: diag-mul 0.01");
    check(!command.solver_.force_converge_, "defaults: force-converge off");
    check(!command.solver_.no_converge_, "defaults: allow-no-converge off");
    check(!command.solver_.allow_constrained_run_, "defaults: amzvc off");
    check(!command.solver_.within_family_, "defaults: within-family off");
    // The MLMA slice.
    check(command.subtract_grm_file_.empty(), "defaults: subtract-grm unset");
    check(!command.inbred_, "defaults: inbred off");
    check(!command.no_adjust_covariates_, "defaults: covariate adjustment on");
    check(command.runtime_.threads_ == 0, "defaults: threads follow the environment");
    check(command.runtime_.out_ == "out", "defaults: out");
    // The association-scan device: cpu keeps the pinned CPU code path.
    check(command.device_ == "cpu", "defaults: cpu association device");
    check(command.gpu_id_ == 0, "defaults: gpu id 0");
    // Fields without a new-CLI option keep their unset sentinels: no
    // likelihood-ratio, bending, prediction or output-trigger state leaks in.
    check(!command.solver_.no_likelihood_ratio_test_, "defaults: no LRT state");
    check(!command.solver_.bending_, "defaults: no bending state");
    check(!command.solver_.unit_diagonal_, "defaults: no diag-one state");
    check(!command.solver_.predict_random_effects_, "defaults: no pred-rand state");
    check(!command.solver_.cross_validation_, "defaults: no cvblup state");
}

void check_explicit_mapping(const TempFiles& files) {
    const std::string grm = std::string("grm");
    const cli::MlmaParseResult explicit_parse =
        parse({"mlma", "model", "--mbfile", "list.txt", "--mgrm", "grms.txt", "--input-format", "gz",
               "--pheno", pheno_text, "--mpheno", "2", "--qcovar", path_text(files.qcovar_), "--covar",
               path_text(files.covar_), "--algorithm", "2", "--maxit", "50", "--priors", "0.3", "0.2",
               "--no-constrain", "--within-family", "--inversion", "1", "--diag-adj", "2", "--diag-mul",
               "0.5", "--force-converge", "--allow-no-converge", "--amzvc", "--no-adjust-covariates",
               "--keep", path_text(files.keep_), "--remove", path_text(files.remove_), "--extract",
               path_text(files.keep_), "--exclude", path_text(files.remove_), "--chr", "3", "--maf",
               "0.01", "--max-maf", "0.4", "--threads", "4", "--out", "out"});
    if (!check(explicit_parse.should_run_,
               "explicit: parse unexpectedly failed: " + explicit_parse.error_message_))
        return;
    const cli::MlmaCommand& command = explicit_parse.command_;
    check(command.input_.bfile_.empty() && command.input_.mbfile_ == "list.txt", "explicit: mbfile list");
    check(command.grm_.multi_grm_ && command.grm_.grm_file_ == "grms.txt", "explicit: mgrm list");
    check(!command.grm_.input_binary_, "explicit: gz input format");
    check(command.input_.keep_file_ == path_text(files.keep_), "explicit: keep on the genotype side");
    check(command.input_.remove_file_ == path_text(files.remove_), "explicit: remove on the genotype side");
    check(command.input_.extract_file_ == path_text(files.keep_), "explicit: extract");
    check(command.input_.exclude_file_ == path_text(files.remove_), "explicit: exclude");
    check(command.input_.chr_ == 3, "explicit: chr");
    check(command.input_.maf_ == 0.01 && command.input_.max_maf_ == 0.4, "explicit: maf filters");
    check(command.pheno_.selected_trait_ == 2, "explicit: mpheno selects the trait column");
    check(command.pheno_.quantitative_covariate_file_ == path_text(files.qcovar_), "explicit: qcovar");
    check(command.pheno_.covariate_file_ == path_text(files.covar_), "explicit: covar");
    check(command.solver_.algorithm_ == 2, "explicit: EM algorithm");
    check(command.solver_.max_iterations_ == 50, "explicit: maxit");
    check(command.solver_.prior_proportions_.size() == 2, "explicit: priors list");
    check(command.solver_.no_constraint_, "explicit: no-constrain");
    check(command.solver_.within_family_, "explicit: within-family");
    check(command.solver_.inversion_method_ == 1, "explicit: inversion");
    check(command.solver_.diagonal_adjustment_ == 2, "explicit: diag-adj");
    check(command.solver_.diagonal_multiplier_ == 0.5, "explicit: diag-mul");
    check(command.solver_.force_converge_, "explicit: force-converge");
    check(command.solver_.no_converge_, "explicit: allow-no-converge");
    check(command.solver_.allow_constrained_run_, "explicit: amzvc");
    check(command.no_adjust_covariates_, "explicit: no-adjust-covariates");
    check(command.runtime_.threads_ == 4, "explicit: threads");
    check(command.runtime_.out_ == "out", "explicit: out");

    // The --grm spelling and the fixed variance list.
    const cli::MlmaParseResult fixed =
        parse({"mlma", "model", "--bfile", "data", "--grm", grm, "--subtract-grm", "removed",
               "--pheno", pheno_text, "--fixed-var", "0.25", "0.75", "--out", "out"});
    if (check(fixed.should_run_, "explicit: fixed-var parse failed: " + fixed.error_message_)) {
        check(!fixed.command_.grm_.multi_grm_ && fixed.command_.grm_.grm_file_ == grm, "explicit: grm prefix");
        check(fixed.command_.grm_.input_binary_, "explicit: the binary default");
        check(fixed.command_.subtract_grm_file_ == "removed", "explicit: subtract-grm pairs with grm");
        check(fixed.command_.solver_.fixed_variance_, "explicit: fixed-var sets the fixed flag");
        check(fixed.command_.solver_.prior_variances_.size() == 2, "explicit: fixed-var fills the priors list");
    }

    // The no-GRM construction mode with the inbred diagonal.
    const cli::MlmaParseResult inbred =
        parse({"mlma", "model", "--bfile", "data", "--pheno", pheno_text, "--inbred", "--out", "out"});
    check(inbred.should_run_, "explicit: the constructed-GRM run parses: " + inbred.error_message_);
    check(inbred.command_.grm_.grm_file_.empty(), "explicit: constructed GRM keeps the empty prefix");
    check(inbred.command_.inbred_, "explicit: inbred diagonal");

    // The loco action shares the grammar.
    const cli::MlmaParseResult loco_parse =
        parse({"mlma", "loco", "--bfile", "data", "--pheno", pheno_text, "--out", "out"});
    check(loco_parse.should_run_ && loco_parse.command_.action_ == cli::MlmaAction::Loco,
          "explicit: the loco action maps onto Loco");

    // Both actions take the association-scan device spelling.
    for (const std::string action : {"model", "loco"}) {
        const cli::MlmaParseResult cpu = parse(
            {"mlma", action, "--bfile", "data", "--pheno", pheno_text, "--out", "out", "--device", "cpu"});
        check(cpu.should_run_ && cpu.command_.device_ == "cpu" && cpu.command_.gpu_id_ == 0,
              "explicit: " + action + " device cpu: " + cpu.error_message_);
        const cli::MlmaParseResult cuda = parse({"mlma", action, "--bfile", "data", "--pheno", pheno_text,
                                                 "--out", "out", "--device", "cuda", "--gpu-id", "2"});
        check(cuda.should_run_ && cuda.command_.device_ == "cuda" && cuda.command_.gpu_id_ == 2,
              "explicit: " + action + " device cuda: " + cuda.error_message_);
        const cli::MlmaParseResult metal = parse({"mlma", action, "--bfile", "data", "--pheno", pheno_text,
                                                  "--out", "out", "--device", "metal", "--gpu-id", "1"});
        check(metal.should_run_ && metal.command_.device_ == "metal" && metal.command_.gpu_id_ == 1,
              "explicit: " + action + " device metal: " + metal.error_message_);
    }
}

void check_usage_errors(const TempFiles& files) {
    const std::string grm = std::string("grm");
    expect_usage_error("missing out", {"mlma", "model", "--bfile", "data", "--pheno", "pheno.txt"});
    expect_usage_error("missing pheno", {"mlma", "model", "--bfile", "data", "--out", "out"});
    expect_usage_error("missing genotype input", {"mlma", "model", "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("both genotype inputs",
                       {"mlma", "model", "--bfile", "data", "--mbfile", "list.txt", "--pheno", pheno_text,
                        "--out", "out"});
    expect_usage_error("no action", {"mlma", "--bfile", "data", "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("unknown action",
                       {"mlma", "joint", "--bfile", "data", "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("unknown option", extend(base_arguments(), {"--nope"}));
    expect_usage_error("two actions",
                       {"mlma", "model", "loco", "--bfile", "data", "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("model positional junk", extend(base_arguments(), {"junk"}));
    // The legacy triggers are command aliases, not options.
    expect_usage_error("legacy model trigger rejected", extend(base_arguments(), {"--mlma"}));
    expect_usage_error("legacy loco trigger rejected", extend(base_arguments(), {"--mlma-loco"}));
    expect_usage_error("legacy no-adj spelling rejected",
                       extend(base_arguments(), {"--mlma-no-adj-covar"}));
    expect_usage_error("legacy no-preadj spelling rejected",
                       extend(base_arguments(), {"--mlma-no-preadj-covar"}));
    expect_usage_error("legacy subtract spelling rejected",
                       extend(base_arguments(), {"--mlma-subtract-grm", "x.grm"}));
    expect_usage_error("legacy reml rejected", extend(base_arguments(), {"--reml"}));
    expect_usage_error("legacy he rejected", extend(base_arguments(), {"--HEreg"}));
    // The disabled legacy surface must not come back as options.
    expect_usage_error("update-sex rejected", extend(base_arguments(), {"--update-sex", "sex.txt"}));
    expect_usage_error("grm-adj rejected", extend(base_arguments(), {"--grm-adj", "0.5"}));
    expect_usage_error("grm-cutoff rejected", extend(base_arguments(), {"--grm-cutoff", "0.5"}));
    expect_usage_error("dc rejected", extend(base_arguments(), {"--dc", "1"}));
    expect_usage_error("gxe rejected", extend(base_arguments(), {"--gxe", "g.txt"}));
    expect_usage_error("gxqe rejected", extend(base_arguments(), {"--gxqe", "qg.txt"}));
    expect_usage_error("res-diag rejected", extend(base_arguments(), {"--res-diag", "w.txt"}));
    expect_usage_error("prevalence rejected", extend(base_arguments(), {"--prevalence", "0.5"}));
    // The REML-only solver fields.
    expect_usage_error("no-lrt rejected", extend(base_arguments(), {"--no-lrt"}));
    expect_usage_error("lrt rejected", extend(base_arguments(), {"--lrt", "1"}));
    expect_usage_error("bending rejected", extend(base_arguments(), {"--bending"}));
    expect_usage_error("diag-one rejected", extend(base_arguments(), {"--diag-one"}));
    expect_usage_error("pred-rand rejected", extend(base_arguments(), {"--pred-rand"}));
    expect_usage_error("est-fix rejected", extend(base_arguments(), {"--est-fix"}));
    expect_usage_error("est-fix-varcov rejected", extend(base_arguments(), {"--est-fix-varcov"}));
    expect_usage_error("cvblup rejected", extend(base_arguments(), {"--cvblup"}));
    // The subtraction pair rules.
    expect_usage_error("subtract without grm",
                       {"mlma", "model", "--bfile", "data", "--subtract-grm", "removed", "--pheno",
                        pheno_text, "--out", "out"});
    expect_usage_error("subtract with mgrm",
                       {"mlma", "model", "--bfile", "data", "--mgrm", "grms.txt", "--subtract-grm",
                        "removed", "--pheno", pheno_text, "--out", "out"});
    // The format spelling needs a GRM input.
    expect_usage_error("input-format without grm",
                       extend(base_arguments(), {"--input-format", "gz"}));
    // The inbred diagonal is the construction mode of the built GRM; it must
    // not silently do nothing beside a GRM input.
    expect_usage_error("inbred with grm", extend(base_arguments(), {"--grm", grm, "--inbred"}));
    expect_usage_error("inbred with mgrm",
                       {"mlma", "model", "--bfile", "data", "--mgrm", "grms.txt", "--inbred",
                        "--pheno", pheno_text, "--out", "out"});
    // The GRM input rule.
    expect_usage_error("both grm inputs",
                       extend(base_arguments(), {"--grm", grm, "--mgrm", "grms.txt"}));
    // The solver value rules.
    expect_usage_error("priors-var and fixed-var",
                       extend(base_arguments(), {"--grm", grm, "--priors-var", "0.3", "--fixed-var", "0.3"}));
    expect_usage_error("priors nan", extend(base_arguments(), {"--grm", grm, "--priors", "nan"}));
    expect_usage_error("priors inf", extend(base_arguments(), {"--grm", grm, "--priors", "inf"}));
    expect_usage_error("priors above one", extend(base_arguments(), {"--grm", grm, "--priors", "1.5"}));
    expect_usage_error("priors below minus ten", extend(base_arguments(), {"--grm", grm, "--priors", "-11"}));
    expect_usage_error("priors-var nan", extend(base_arguments(), {"--grm", grm, "--priors-var", "nan"}));
    expect_usage_error("fixed-var nan", extend(base_arguments(), {"--grm", grm, "--fixed-var", "-inf"}));
    expect_usage_error("diag-mul nan", extend(base_arguments(), {"--grm", grm, "--diag-mul", "nan"}));
    expect_usage_error("maxit zero", extend(base_arguments(), {"--maxit", "0"}));
    expect_usage_error("maxit above ceiling", extend(base_arguments(), {"--maxit", "10001"}));
    expect_usage_error("algorithm out of range", extend(base_arguments(), {"--algorithm", "3"}));
    expect_usage_error("inversion out of range", extend(base_arguments(), {"--inversion", "6"}));
    expect_usage_error("diag-adj out of range", extend(base_arguments(), {"--diag-adj", "3"}));
    expect_usage_error("mpheno zero", extend(base_arguments(), {"--mpheno", "0"}));
    expect_usage_error("mpheno negative", extend(base_arguments(), {"--mpheno", "-1"}));
    expect_usage_error("mpheno not a number", extend(base_arguments(), {"--mpheno", "x"}));
    expect_usage_error("threads zero", extend(base_arguments(), {"--threads", "0"}));
    expect_usage_error("threads above ceiling", extend(base_arguments(), {"--threads", "1001"}));
    expect_usage_error("maf above half", extend(base_arguments(), {"--maf", "0.6"}));
    expect_usage_error("maf nan", extend(base_arguments(), {"--maf", "nan"}));
    expect_usage_error("maf inf", extend(base_arguments(), {"--maf", "inf"}));
    expect_usage_error("max-maf nan", extend(base_arguments(), {"--max-maf", "nan"}));
    expect_usage_error("max-maf inf", extend(base_arguments(), {"--max-maf", "inf"}));
    expect_usage_error("max-maf zero", extend(base_arguments(), {"--max-maf", "0"}));
    expect_usage_error("max-maf above half", extend(base_arguments(), {"--max-maf", "0.6"}));
    expect_usage_error("maf above max-maf",
                       extend(base_arguments(), {"--maf", "0.4", "--max-maf", "0.2"}));
    expect_usage_error("chr zero", extend(base_arguments(), {"--chr", "0"}));
    expect_usage_error("missing pheno file",
                       extend({"mlma", "model", "--bfile", "data", "--out", "out"},
                              {"--pheno", "does_not_exist.txt"}));
    expect_usage_error("missing keep file", extend(base_arguments(), {"--keep", "missing.txt"}));
    expect_usage_error("missing remove file", extend(base_arguments(), {"--remove", "missing.txt"}));
    expect_usage_error("input-format invalid", extend(base_arguments(), {"--grm", grm, "--input-format", "text"}));
    expect_usage_error("loco input-format without grm",
                       {"mlma", "loco", "--bfile", "data", "--input-format", "gz", "--pheno", pheno_text,
                        "--out", "out"});
    // The association-scan device rules.
    expect_usage_error("device invalid", extend(base_arguments(), {"--device", "tpu"}));
    expect_usage_error("gpu-id negative", extend(base_arguments(), {"--device", "cuda", "--gpu-id", "-1"}));
    expect_usage_error("gpu-id with default device", extend(base_arguments(), {"--gpu-id", "1"}));
    expect_usage_error("gpu-id with cpu", extend(base_arguments(), {"--device", "cpu", "--gpu-id", "1"}));
    expect_usage_error("loco gpu-id with cpu",
                       extend({"mlma", "loco", "--bfile", "data", "--pheno", pheno_text, "--out", "out"},
                              {"--device", "cpu", "--gpu-id", "0"}));
    expect_usage_error("gpu-id not a number",
                       extend(base_arguments(), {"--device", "cuda", "--gpu-id", "x"}));

    // The accepted spellings with real files stay valid.
    const cli::MlmaParseResult filters =
        parse(extend(base_arguments(), {"--grm", grm,
                                        "--subtract-grm", "removed",
                                        "--keep", path_text(files.keep_),
                                        "--remove", path_text(files.remove_)}));
    check(filters.should_run_, "keep/remove with real files must parse: " + filters.error_message_);
}

void check_region_filters(const TempFiles& files) {
    const cli::MlmaParseResult model = parse(extend(
        base_arguments(),
        {"--extract-snp", "rs1", "--exclude-region-snp", "rs2", "25", "--extract-region-bp", "2",
         "1000", "25", "--exclude-region-bp", "3", "2000", "25"}));
    if (check(model.should_run_, "regions model: " + model.error_message_)) {
        const cli::RegionFilterOptions& region = model.command_.region_;
        check(region.extract_snp_ == "rs1", "regions model: extract-snp");
        check(region.exclude_region_snp_ == "rs2" && region.exclude_region_snp_kb_ == 25,
              "regions model: exclude-region-snp keeps kb");
        check(region.extract_region_chr_ == 2 && region.extract_region_bp_ == 1000 &&
                  region.extract_region_kb_ == 25,
              "regions model: extract-region-bp keeps bp and kb");
        check(region.exclude_region_chr_ == 3 && region.exclude_region_bp_ == 2000 &&
                  region.exclude_region_kb_ == 25,
              "regions model: exclude-region-bp keeps bp and kb");
    }
    const cli::MlmaParseResult loco =
        parse({"mlma", "loco", "--bfile", "data", "--pheno", pheno_text, "--exclude-snp", "rs2",
               "--extract-region-snp", "rs1", "50", "--out", "out"});
    check(loco.should_run_ && loco.command_.region_.exclude_snp_ == "rs2" &&
              loco.command_.region_.extract_region_snp_ == "rs1" &&
              loco.command_.region_.extract_region_snp_kb_ == 50,
          "regions loco: the shared filters parse: " + loco.error_message_);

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

    const std::vector<std::string> dosage_base = {
        "mlma", "model", "--dosage-mach", path_text(files.dose_), path_text(files.info_),
        "--pheno", pheno_text, "--out", "out"};
    for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp"}) {
        expect_usage_error("regions dosage " + flag, extend(dosage_base, {flag, "rs1", "2"}));
    }
    for (const std::string& flag : {"--extract-region-bp", "--exclude-region-bp"}) {
        expect_usage_error("regions dosage " + flag, extend(dosage_base, {flag, "1", "100", "2"}));
    }
    const cli::MlmaParseResult dosage_snp = parse(extend(dosage_base, {"--extract-snp", "rs1"}));
    check(dosage_snp.should_run_ && dosage_snp.command_.region_.extract_snp_ == "rs1",
          "regions dosage: the single-SNP pair stays available");

    // Shared dosage rules: quality options need a dosage source, and the
    // chromosome filters are inactive for one.
    expect_usage_error("imput-rsq without dosage", extend(base_arguments(), {"--imput-rsq", "0.8"}));
    expect_usage_error("update-imput-rsq without dosage",
                       extend(base_arguments(), {"--update-imput-rsq", path_text(files.rsq_)}));
    expect_usage_error("dosage with chr", extend(dosage_base, {"--chr", "1"}));
    expect_usage_error("dosage with autosome", extend(dosage_base, {"--autosome"}));
    const cli::MlmaParseResult kept = parse(extend(base_arguments(), {"--imput-rsq", "0.8"}));
    check(!kept.should_run_ &&
              kept.error_message_ == "--imput-rsq and --update-imput-rsq require dosage input",
          "imput-rsq without dosage message: " + kept.error_message_);
}

void check_help() {
    const cli::MlmaParseResult root = parse({"mlma", "--help"});
    check(!root.should_run_ && root.exit_code_ == 0, "root help: exit code 0 expected");
    check(!root.help_text_.empty(), "root help: help text expected");
    check(root.help_text_.find("model") != std::string::npos, "root help: mentions the model action");
    check(root.help_text_.find("loco") != std::string::npos, "root help: mentions the loco action");

    const cli::MlmaParseResult model = parse({"mlma", "model", "--help"});
    check(!model.should_run_ && model.exit_code_ == 0, "model help: exit code 0 expected");
    check(model.help_text_.find("--bfile") != std::string::npos, "model help: lists --bfile");
    check(model.help_text_.find("--mbfile") != std::string::npos, "model help: lists --mbfile");
    check(model.help_text_.find("--grm") != std::string::npos, "model help: lists --grm");
    check(model.help_text_.find("--mgrm") != std::string::npos, "model help: lists --mgrm");
    check(model.help_text_.find("--input-format") != std::string::npos, "model help: lists --input-format");
    check(model.help_text_.find("--subtract-grm") != std::string::npos, "model help: lists --subtract-grm");
    check(model.help_text_.find("--inbred") != std::string::npos, "model help: lists --inbred");
    check(model.help_text_.find("--pheno") != std::string::npos, "model help: lists --pheno");
    check(model.help_text_.find("--mpheno") != std::string::npos, "model help: lists --mpheno");
    check(model.help_text_.find("--qcovar") != std::string::npos, "model help: lists --qcovar");
    check(model.help_text_.find("--covar") != std::string::npos, "model help: lists --covar");
    check(model.help_text_.find("--algorithm") != std::string::npos, "model help: lists --algorithm");
    check(model.help_text_.find("--maxit") != std::string::npos, "model help: lists --maxit");
    check(model.help_text_.find("--priors") != std::string::npos, "model help: lists --priors");
    check(model.help_text_.find("--fixed-var") != std::string::npos, "model help: lists --fixed-var");
    check(model.help_text_.find("--no-constrain") != std::string::npos, "model help: lists --no-constrain");
    check(model.help_text_.find("--within-family") != std::string::npos, "model help: lists --within-family");
    check(model.help_text_.find("--inversion") != std::string::npos, "model help: lists --inversion");
    check(model.help_text_.find("--diag-adj") != std::string::npos, "model help: lists --diag-adj");
    check(model.help_text_.find("--force-converge") != std::string::npos, "model help: lists --force-converge");
    check(model.help_text_.find("--allow-no-converge") != std::string::npos,
          "model help: lists --allow-no-converge");
    check(model.help_text_.find("--amzvc") != std::string::npos, "model help: lists --amzvc");
    check(model.help_text_.find("--no-adjust-covariates") != std::string::npos,
          "model help: lists --no-adjust-covariates");
    check(model.help_text_.find("--keep") != std::string::npos, "model help: lists --keep");
    check(model.help_text_.find("--out") != std::string::npos, "model help: lists --out");
    check(model.help_text_.find("--threads") != std::string::npos, "model help: lists --threads");
    check(model.help_text_.find("--device") != std::string::npos, "model help: lists --device");
    check(model.help_text_.find("--gpu-id") != std::string::npos, "model help: lists --gpu-id");
    // The REML-only and disabled spellings stay out of the help.
    check(model.help_text_.find("--no-lrt") == std::string::npos, "model help: no --no-lrt");
    check(model.help_text_.find("--bending") == std::string::npos, "model help: no --bending");
    check(model.help_text_.find("--diag-one") == std::string::npos, "model help: no --diag-one");
    check(model.help_text_.find("--pred-rand") == std::string::npos, "model help: no --pred-rand");
    check(model.help_text_.find("--est-fix") == std::string::npos, "model help: no --est-fix");
    check(model.help_text_.find("--cvblup") == std::string::npos, "model help: no --cvblup");
    check(model.help_text_.find("--prevalence") == std::string::npos, "model help: no --prevalence");
    check(model.help_text_.find("--grm-adj") == std::string::npos, "model help: no --grm-adj");
    check(model.help_text_.find("--grm-cutoff") == std::string::npos, "model help: no --grm-cutoff");
    check(model.help_text_.find("--dc ") == std::string::npos, "model help: no --dc");
    check(model.help_text_.find("--update-sex") == std::string::npos, "model help: no --update-sex");
    check(model.help_text_.find("--gxe") == std::string::npos, "model help: no --gxe");
    check(model.help_text_.find("--mlma") == std::string::npos, "model help: no legacy spellings");
    // The shared --keep/--remove are registered exactly once.
    const std::string& text = model.help_text_;
    check(text.find("--keep") != std::string::npos && text.find("--keep") == text.rfind("--keep"),
          "model help: --keep appears once");

    const cli::MlmaParseResult short_flag = parse({"mlma", "model", "-h"});
    check(!short_flag.should_run_ && short_flag.exit_code_ == 0, "model -h: exit code 0 expected");

    // Help short-circuits the required options and the input rule.
    const cli::MlmaParseResult bare = parse({"mlma", "loco", "--help"});
    check(!bare.should_run_ && bare.exit_code_ == 0, "bare loco help: exit code 0 expected");
    check(bare.help_text_.find("--subtract-grm") != std::string::npos,
          "loco help: lists --subtract-grm");
    check(bare.help_text_.find("--no-adjust-covariates") != std::string::npos,
          "loco help: lists --no-adjust-covariates");
}

} // namespace

int main() {
    TempFiles files;
    pheno_text = path_text(files.pheno_);
    check_defaults();
    check_explicit_mapping(files);
    check_usage_errors(files);
    check_region_filters(files);
    check_help();

    if (failures != 0) {
        std::cerr << failures << " mlma CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "mlma CLI parser checks passed" << std::endl;
    return 0;
}
