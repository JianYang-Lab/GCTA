// Parser unit tests for the migration-period `next fastgwa` command tree.
// The tests only exercise cli::parse_fastgwa_command: every usage error must
// come back as exit code 2 without touching the logger, and help must come
// back as exit code 0, both before any data file is read.

#include "cli/FastGwaCli.h"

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
    for (std::string& token : tokens) {
        argv.push_back(token.data());
    }
    return argv;
}

cli::FastGwaParseResult parse(const std::vector<std::string>& arguments) {
    std::vector<std::string> tokens = arguments;
    std::vector<char*> argv = make_argv(tokens);
    return cli::parse_fastgwa_command(static_cast<int>(argv.size()), argv.data());
}

// The ExistingFile validators need real files; they live in a directory under
// the ctest working directory (unique per build) and are removed when the
// guard goes out of scope.
struct TempFiles {
    std::filesystem::path directory_;
    std::filesystem::path pheno_;
    std::filesystem::path keep_;
    std::filesystem::path remove_;
    std::filesystem::path extract_;
    std::filesystem::path exclude_;
    std::filesystem::path update_ref_;
    std::filesystem::path update_freq_;
    std::filesystem::path update_sex_;
    std::filesystem::path qcovar_;
    std::filesystem::path covar_;
    std::filesystem::path rcovar_;
    std::filesystem::path envir_;
    std::filesystem::path test_covar_;
    std::filesystem::path sample_;
    std::filesystem::path bgen_;
    std::filesystem::path mbgen_;
    std::filesystem::path mpfile_;
    std::filesystem::path mbpfile_;
    std::filesystem::path set_list_;

    TempFiles() : directory_(std::filesystem::path("fastgwa_cli_test_files")) {
        std::filesystem::create_directories(directory_);
        pheno_ = write("pheno.txt", "F1 I1 0.5\n");
        keep_ = write("keep.txt", "F1 I1\n");
        remove_ = write("remove.txt", "F1 I2\n");
        extract_ = write("extract.txt", "rs1\n");
        exclude_ = write("exclude.txt", "rs2\n");
        update_ref_ = write("ref.txt", "rs1 A G\n");
        update_freq_ = write("freq.txt", "rs1 0.3\n");
        update_sex_ = write("sex.txt", "F1 I1 1\n");
        qcovar_ = write("qcovar.txt", "F1 I1 0.5\n");
        covar_ = write("covar.txt", "F1 I1 1\n");
        rcovar_ = write("rcovar.txt", "F1 I1 1\n");
        envir_ = write("envir.txt", "F1 I1 0.2\n");
        test_covar_ = write("test_covar.txt", "F1 I1 1\n");
        sample_ = write("sample.txt", "ID1 ID2 missing sex pheno\n0 0 0 0 0\nF1 I1 0 1 0.5\n");
        bgen_ = write("test.bgen", "bgen");
        mbgen_ = write("mbgen.txt", "test.bgen\n");
        mpfile_ = write("mpfile.txt", "pfile_prefix\n");
        mbpfile_ = write("mbpfile.txt", "bpfile_prefix\n");
        set_list_ = write("sets.txt", "GENE1 rs1 rs2\n");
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

// Base arguments of one action: lr runs without the sparse GRM, the mixed
// models require it, and load-model takes the saved-model prefix positional
// and rejects the phenotype slice.
std::vector<std::string> base_arguments(const std::string& action) {
    std::vector<std::string> arguments = {"fastgwa"};
    if (action == "load-model") {
        arguments.push_back("load-model");
        arguments.push_back("saved_model");
    } else {
        arguments.push_back(action);
        if (action != "lr") {
            arguments.push_back("--grm-sparse");
            arguments.push_back("sparse");
        }
        arguments.push_back("--pheno");
        arguments.push_back(pheno_text);
    }
    std::vector<std::string> tail = {"--bfile", "data", "--out", "out"};
    arguments.insert(arguments.end(), tail.begin(), tail.end());
    return arguments;
}

std::vector<std::string> extend(std::vector<std::string> arguments,
                                const std::vector<std::string>& extra) {
    arguments.insert(arguments.end(), extra.begin(), extra.end());
    return arguments;
}

// The BGEN variant of the base arguments: same grammar, BGEN source plus the
// required sample file. The --hard-call-thresh/--dosage-call value rules are
// only reachable on this base.
std::vector<std::string> bgen_arguments(const std::string& action, const TempFiles& files) {
    std::vector<std::string> arguments = {"fastgwa"};
    if (action == "load-model") {
        arguments.push_back("load-model");
        arguments.push_back("saved_model");
    } else {
        arguments.push_back(action);
        if (action != "lr") {
            arguments.push_back("--grm-sparse");
            arguments.push_back("sparse");
        }
        arguments.push_back("--pheno");
        arguments.push_back(pheno_text);
    }
    std::vector<std::string> tail = {"--bgen", path_text(files.bgen_), "--sample",
                                     path_text(files.sample_), "--out", "out"};
    arguments.insert(arguments.end(), tail.begin(), tail.end());
    return arguments;
}

void expect_usage_error(const std::string& label, const std::vector<std::string>& arguments) {
    const cli::FastGwaParseResult result = parse(arguments);
    check(!result.should_run_, label + ": unexpectedly parsed as a run");
    check(result.exit_code_ == 2, label + ": exit code is " + std::to_string(result.exit_code_));
    check(!result.error_message_.empty(), label + ": error message is empty");
    check(result.help_text_.empty(), label + ": help text should be empty");
}

void check_defaults() {
    const cli::FastGwaParseResult result = parse(base_arguments("lr"));
    if (!check(result.should_run_, "defaults: parse unexpectedly failed: " + result.error_message_)) return;
    const cli::FastGwaCommand& command = result.command_;
    check(command.action_ == cli::FastGwaAction::Lr, "defaults: wrong action");
    // The runtime side.
    check(command.runtime_.out_ == "out", "defaults: out");
    check(command.runtime_.threads_ == 0, "defaults: threads follow the environment");
    // The genotype input side; the MAF pair defaults are the typed FastFAM
    // defaults (min 0, max 0.5), so the runner needs no unset mapping.
    check(command.input_.bfile_ == "data", "defaults: bfile");
    check(command.input_.mbfile_.empty(), "defaults: mbfile unset");
    check(command.input_.keep_file_.empty() && command.input_.remove_file_.empty(),
          "defaults: keep/remove unset");
    check(command.input_.extract_file_.empty() && command.input_.exclude_file_.empty(),
          "defaults: extract/exclude unset");
    check(command.input_.chr_ == 0, "defaults: chr unset");
    check(!command.input_.autosome_, "defaults: autosome unset");
    check(command.input_.maf_ == 0.0 && command.input_.max_maf_ == 0.5,
          "defaults: the FastFAM MAF pair (min 0, max 0.5) lives in the config");
    check(command.input_.autosome_num_ == 22, "defaults: autosome-num 22");
    check(command.input_.update_ref_allele_file_.empty() && command.input_.update_freq_file_.empty(),
          "defaults: update files unset");
    check(command.input_.update_sex_file_.empty(), "defaults: update-sex unset");
    // The family input side.
    check(command.genotype_.bgen_file_.empty() && command.genotype_.mbgen_file_.empty(),
          "defaults: bgen inputs unset");
    check(command.genotype_.pfile_.empty() && command.genotype_.bpfile_.empty(),
          "defaults: pfile/bpfile unset");
    check(command.genotype_.mpfile_.empty() && command.genotype_.mbpfile_.empty(),
          "defaults: mpfile/mbpfile unset");
    check(command.genotype_.sample_file_.empty(), "defaults: sample unset");
    check(command.genotype_.geno_ == 1.0, "defaults: geno 1");
    check(command.genotype_.info_ == 0.0, "defaults: info 0");
    check(command.genotype_.dc_ == -1.0, "defaults: dc -1");
    check(command.genotype_.hard_call_thresh_ == 0.9, "defaults: hard-call-thresh 0.9");
    check(!command.genotype_.dosage_call_, "defaults: dosage-call off");
    check(!command.genotype_.no_filter_, "defaults: nofilter off");
    check(!command.genotype_.implicit_no_filter_, "defaults: no injected nofilter");
    // The phenotype side.
    check(command.pheno_.phenotype_file_ == pheno_text, "defaults: pheno");
    check(command.pheno_.selected_trait_ == 1, "defaults: trait column 1");
    check(command.pheno_.quantitative_covariate_file_.empty() && command.pheno_.covariate_file_.empty(),
          "defaults: qcovar/covar unset");
    // The covariate side.
    check(command.covar_.rcovar_file_.empty() && command.covar_.envir_file_.empty(),
          "defaults: rcovar/envir unset");
    check(command.covar_.covar_maxlevel_ == 33, "defaults: covar-maxlevel 33");
    check(command.covar_.test_covar_file_.empty(), "defaults: test-covar unset");
    // The modifier side: the FastFAM defaults.
    check(!command.modifiers_.model_only_, "defaults: model-only off");
    check(!command.modifiers_.save_residual_, "defaults: save-residual off");
    check(!command.modifiers_.save_inv_, "defaults: save-inv off");
    check(command.modifiers_.load_inv_file_.empty(), "defaults: load-inv unset");
    check(!command.modifiers_.save_bin_, "defaults: save-bin off");
    check(!command.modifiers_.save_pheno_, "defaults: save-pheno off");
    check(!command.modifiers_.joint_covar_, "defaults: joint-covar off");
    check(!command.modifiers_.force_gwa_, "defaults: force-gwa off");
    check(command.modifiers_.grm_sparse_file_.empty(), "defaults: grm-sparse unset on lr");
    check(command.modifiers_.seed_ == 0, "defaults: seed 0");
    check(!command.modifiers_.c_inf_, "defaults: c-inf off");
    check(!command.modifiers_.c_inf_no_filter_, "defaults: c-inf-no-filter off");
    check(!command.modifiers_.reml_detail_, "defaults: reml-detail off");
    check(command.modifiers_.h2_limit_ == 1.6, "defaults: h2-limit 1.6");
    check(command.modifiers_.est_vg_ == cli::FastGwaVgEstimator::Reml, "defaults: REML Vg estimator");
    check(command.modifiers_.ge_.empty(), "defaults: ge unset");
    check(!command.modifiers_.rel_only_, "defaults: rel-only off");
    check(command.modifiers_.inverse_ == cli::FastGwaInverseMethod::Ldlt, "defaults: ldlt inversion");
    check(command.modifiers_.grid_size_ == 11, "defaults: grid-size 11");
    check(!command.modifiers_.optimal_rho_, "defaults: optimal-rho off");
    check(!command.modifiers_.no_sandwich_, "defaults: sandwich on");
    check(command.modifiers_.cv_threshold_ == 0.1, "defaults: cv-threshold 0.1");
    check(command.modifiers_.tao_start_ == 0.0, "defaults: tao-start 0");
    // The load-model slice.
    check(command.model_prefix_.empty(), "defaults: load-model slice unset");
}

void check_actions() {
    const std::vector<std::pair<std::string, cli::FastGwaAction>> actions = {
        {"lr", cli::FastGwaAction::Lr},
        {"mlm", cli::FastGwaAction::Mlm},
        {"exact", cli::FastGwaAction::Exact},
        {"binary", cli::FastGwaAction::Binary},
        {"load-model", cli::FastGwaAction::LoadModel},
    };
    for (const auto& [action, expected] : actions) {
        const cli::FastGwaParseResult result = parse(base_arguments(action));
        if (!check(result.should_run_, action + ": parse unexpectedly failed: " + result.error_message_))
            continue;
        check(result.command_.action_ == expected, action + ": wrong action mapping");
    }
}

void check_explicit_mapping(const TempFiles& files) {
    // The mlm action carries the widest grammar; one run maps every option it
    // offers.
    const cli::FastGwaParseResult explicit_parse = parse({"fastgwa", "mlm", "--mbfile", "list.txt", "--grm-sparse", "sparse", "--pheno", pheno_text,
                                                          "--mpheno", "2", "--qcovar", path_text(files.qcovar_), "--covar", path_text(files.covar_),
                                                          "--rcovar", path_text(files.rcovar_), "--covar-maxlevel", "10", "--test-covar",
                                                          path_text(files.test_covar_), "--envir", path_text(files.envir_), "--grid-size", "5",
                                                          "--optimal-rho", "--no-sandwich", "--est-vg", "HE", "--ge", "0.3", "0.2", "--rel-only",
                                                          "--load-inv", "inv", "--reml-detail", "--c-inf", "--c-inf-no-filter", "--save-residual",
                                                          "--model-only", "--save-pheno", "--joint-covar", "--force-gwa", "--h2-limit", "2.5",
                                                          "--seed", "12345", "--save-bin", "--nofilter", "--keep",
                                                          path_text(files.keep_), "--remove", path_text(files.remove_), "--extract",
                                                          path_text(files.extract_), "--exclude", path_text(files.exclude_), "--chr", "3", "--autosome",
                                                          "--autosome-num", "30", "--maf", "0.01", "--max-maf", "0.4", "--update-ref-allele",
                                                          path_text(files.update_ref_), "--update-freq", path_text(files.update_freq_), "--update-sex",
                                                          path_text(files.update_sex_), "--geno", "0.02", "--info", "0.8", "--dc", "0.5",
                                                          "--threads", "4", "--out", "out"});
    if (!check(explicit_parse.should_run_,
               "explicit: parse unexpectedly failed: " + explicit_parse.error_message_))
        return;
    const cli::FastGwaCommand& command = explicit_parse.command_;
    check(command.action_ == cli::FastGwaAction::Mlm, "explicit: mlm action");
    check(command.input_.bfile_.empty() && command.input_.mbfile_ == "list.txt", "explicit: mbfile list");
    check(command.input_.keep_file_ == path_text(files.keep_), "explicit: keep");
    check(command.input_.remove_file_ == path_text(files.remove_), "explicit: remove");
    check(command.input_.extract_file_ == path_text(files.extract_), "explicit: extract");
    check(command.input_.exclude_file_ == path_text(files.exclude_), "explicit: exclude");
    check(command.input_.chr_ == 3 && command.input_.autosome_, "explicit: chr and autosome");
    check(command.input_.autosome_num_ == 30, "explicit: autosome-num");
    check(command.input_.maf_ == 0.01 && command.input_.max_maf_ == 0.4, "explicit: maf filters");
    check(command.input_.update_ref_allele_file_ == path_text(files.update_ref_), "explicit: update-ref-allele");
    check(command.input_.update_freq_file_ == path_text(files.update_freq_), "explicit: update-freq");
    check(command.input_.update_sex_file_ == path_text(files.update_sex_), "explicit: update-sex");
    check(command.genotype_.sample_file_.empty(), "explicit: sample unset for non-BGEN");
    check(command.genotype_.hard_call_thresh_ == 0.9 && !command.genotype_.dosage_call_,
          "explicit: the BGEN compat options stay at their defaults off a BGEN input");
    check(command.genotype_.geno_ == 0.02 && command.genotype_.info_ == 0.8, "explicit: geno/info");
    check(command.genotype_.dc_ == 0.5, "explicit: dc");
    check(command.genotype_.no_filter_, "explicit: nofilter");
    check(!command.genotype_.implicit_no_filter_, "explicit: nonzero maf/geno inject nothing");
    check(command.pheno_.selected_trait_ == 2, "explicit: mpheno selects the trait column");
    check(command.pheno_.quantitative_covariate_file_ == path_text(files.qcovar_), "explicit: qcovar");
    check(command.pheno_.covariate_file_ == path_text(files.covar_), "explicit: covar");
    check(command.covar_.rcovar_file_ == path_text(files.rcovar_), "explicit: rcovar");
    check(command.covar_.covar_maxlevel_ == 10, "explicit: covar-maxlevel");
    check(command.covar_.test_covar_file_ == path_text(files.test_covar_), "explicit: test-covar");
    check(command.covar_.envir_file_ == path_text(files.envir_), "explicit: envir");
    check(command.modifiers_.grm_sparse_file_ == "sparse", "explicit: grm-sparse");
    check(command.modifiers_.grid_size_ == 5, "explicit: grid-size");
    check(command.modifiers_.optimal_rho_, "explicit: optimal-rho");
    check(command.modifiers_.no_sandwich_, "explicit: no-sandwich");
    check(command.modifiers_.est_vg_ == cli::FastGwaVgEstimator::He, "explicit: HE Vg estimator");
    check(command.modifiers_.ge_.size() == 2 && command.modifiers_.ge_[0] == 0.3 &&
              command.modifiers_.ge_[1] == 0.2,
          "explicit: ge pair");
    check(command.modifiers_.rel_only_, "explicit: rel-only");
    check(command.modifiers_.load_inv_file_ == "inv", "explicit: load-inv");
    check(command.modifiers_.reml_detail_, "explicit: reml-detail");
    check(command.modifiers_.c_inf_ && command.modifiers_.c_inf_no_filter_, "explicit: c-inf pair");
    check(command.modifiers_.save_residual_, "explicit: save-residual");
    check(command.modifiers_.model_only_, "explicit: model-only");
    check(command.modifiers_.save_pheno_, "explicit: save-pheno");
    check(command.modifiers_.joint_covar_, "explicit: joint-covar");
    check(command.modifiers_.force_gwa_, "explicit: force-gwa");
    check(command.modifiers_.h2_limit_ == 2.5, "explicit: h2-limit");
    check(command.modifiers_.inverse_ == cli::FastGwaInverseMethod::Ldlt,
          "explicit: the mlm default inversion (no --inverse on mlm)");
    check(command.modifiers_.seed_ == 12345, "explicit: seed");
    check(command.modifiers_.save_bin_, "explicit: save-bin");
    check(command.runtime_.threads_ == 4 && command.runtime_.out_ == "out", "explicit: runtime");

    // The exact action with the BGEN source, the V inverse output, the
    // inversion method and the uint32 seed ceiling; the BGEN dosage compat
    // options pair with the BGEN input.
    const cli::FastGwaParseResult exact_parse =
        parse({"fastgwa", "exact", "--bgen", path_text(files.bgen_), "--sample", path_text(files.sample_),
               "--grm-sparse", "sparse", "--pheno", pheno_text, "--out", "out", "--save-inv", "--est-vg",
               "MCREML", "--ge", "0.5", "0.5", "--inverse", "inv-t1", "--force-gwa", "--h2-limit", "2.5",
               "--hard-call-thresh", "0.8", "--dosage-call", "--seed", "4294967295"});
    if (check(exact_parse.should_run_, "explicit: exact parse failed: " + exact_parse.error_message_)) {
        check(exact_parse.command_.action_ == cli::FastGwaAction::Exact, "explicit: exact action");
        check(exact_parse.command_.genotype_.bgen_file_ == path_text(files.bgen_), "explicit: bgen file");
        check(exact_parse.command_.genotype_.sample_file_ == path_text(files.sample_),
              "explicit: bgen sample file");
        check(exact_parse.command_.genotype_.pfile_.empty(), "explicit: one source only");
        check(exact_parse.command_.genotype_.hard_call_thresh_ == 0.8, "explicit: bgen hard-call-thresh");
        check(exact_parse.command_.genotype_.dosage_call_, "explicit: bgen dosage-call");
        check(exact_parse.command_.modifiers_.save_inv_, "explicit: save-inv");
        check(exact_parse.command_.modifiers_.est_vg_ == cli::FastGwaVgEstimator::Mcreml,
              "explicit: MCREML Vg estimator");
        check(exact_parse.command_.modifiers_.force_gwa_, "explicit: exact force-gwa");
        check(exact_parse.command_.modifiers_.h2_limit_ == 2.5, "explicit: exact h2-limit");
        check(exact_parse.command_.modifiers_.inverse_ == cli::FastGwaInverseMethod::InvT1,
              "explicit: inv-t1 inversion");
        check(exact_parse.command_.modifiers_.seed_ == 4294967295u, "explicit: seed at the uint32 ceiling");
    }

    // The binary action with the fit controls, the tuning pair and the
    // bpfile source.
    const cli::FastGwaParseResult binary_parse =
        parse({"fastgwa", "binary", "--bpfile", "bpfile_prefix", "--grm-sparse", "sparse", "--pheno",
               pheno_text, "--out", "out", "--cv-threshold", "0.2", "--tao-start", "0.5", "--c-inf",
               "--c-inf-no-filter", "--reml-detail", "--dc", "1"});
    if (check(binary_parse.should_run_, "explicit: binary parse failed: " + binary_parse.error_message_)) {
        check(binary_parse.command_.action_ == cli::FastGwaAction::Binary, "explicit: binary action");
        check(binary_parse.command_.genotype_.bpfile_ == "bpfile_prefix", "explicit: bpfile prefix");
        check(binary_parse.command_.modifiers_.cv_threshold_ == 0.2, "explicit: cv-threshold");
        check(binary_parse.command_.modifiers_.tao_start_ == 0.5, "explicit: tao-start");
        check(binary_parse.command_.modifiers_.c_inf_, "explicit: binary c-inf");
        check(binary_parse.command_.modifiers_.c_inf_no_filter_, "explicit: binary c-inf-no-filter");
        check(binary_parse.command_.modifiers_.reml_detail_, "explicit: binary reml-detail");
        check(binary_parse.command_.genotype_.dc_ == 1.0, "explicit: full dc");
    }

    // The lr action with the pfile source and the GxE linear environment.
    const cli::FastGwaParseResult lr_parse =
        parse({"fastgwa", "lr", "--pfile", "pfile_prefix", "--pheno", pheno_text, "--out", "out",
               "--envir", path_text(files.envir_), "--no-sandwich"});
    if (check(lr_parse.should_run_, "explicit: lr parse failed: " + lr_parse.error_message_)) {
        check(lr_parse.command_.action_ == cli::FastGwaAction::Lr, "explicit: lr action");
        check(lr_parse.command_.genotype_.pfile_ == "pfile_prefix", "explicit: pfile prefix");
        check(lr_parse.command_.covar_.envir_file_ == path_text(files.envir_), "explicit: lr envir");
        check(lr_parse.command_.modifiers_.no_sandwich_, "explicit: lr no-sandwich");
        check(!lr_parse.command_.modifiers_.force_gwa_, "explicit: lr has no --force-gwa");
    }

    // The remaining source spellings.
    const cli::FastGwaParseResult mpfile_parse =
        parse({"fastgwa", "mlm", "--mpfile", path_text(files.mpfile_), "--grm-sparse", "sparse",
               "--pheno", pheno_text, "--out", "out"});
    check(mpfile_parse.should_run_ && mpfile_parse.command_.genotype_.mpfile_ == path_text(files.mpfile_),
          "explicit: mpfile list source: " + mpfile_parse.error_message_);
    const cli::FastGwaParseResult mbpfile_parse =
        parse({"fastgwa", "exact", "--mbpfile", path_text(files.mbpfile_), "--grm-sparse", "sparse",
               "--pheno", pheno_text, "--out", "out"});
    check(mbpfile_parse.should_run_ &&
              mbpfile_parse.command_.genotype_.mbpfile_ == path_text(files.mbpfile_),
          "explicit: mbpfile list source: " + mbpfile_parse.error_message_);

    // The load-model action: positional prefix, the environment-free
    // sandwich spelling and the association-loop flags.
    const cli::FastGwaParseResult load_parse =
        parse({"fastgwa", "load-model", "saved_model", "--mbgen", path_text(files.mbgen_), "--sample",
               path_text(files.sample_), "--out", "out", "--seed", "7", "--save-bin", "--nofilter",
               "--no-sandwich"});
    if (check(load_parse.should_run_, "explicit: load-model parse failed: " + load_parse.error_message_)) {
        check(load_parse.command_.action_ == cli::FastGwaAction::LoadModel, "explicit: load-model action");
        check(load_parse.command_.model_prefix_ == "saved_model", "explicit: model prefix positional");
        check(load_parse.command_.genotype_.mbgen_file_ == path_text(files.mbgen_),
              "explicit: mbgen list source");
        check(load_parse.command_.genotype_.sample_file_ == path_text(files.sample_),
              "explicit: mbgen sample file");
        check(load_parse.command_.modifiers_.no_sandwich_, "explicit: load-model no-sandwich");
        check(load_parse.command_.modifiers_.seed_ == 7, "explicit: load-model seed");
        check(load_parse.command_.modifiers_.save_bin_, "explicit: load-model save-bin");
        check(load_parse.command_.genotype_.no_filter_, "explicit: load-model nofilter");
    }
}

void check_input_sources(const TempFiles& files) {
    // The BGEN sources require the sample file.
    expect_usage_error("bgen without sample",
                       {"fastgwa", "lr", "--bgen", path_text(files.bgen_), "--pheno", pheno_text,
                        "--out", "out"});
    expect_usage_error("mbgen without sample",
                       {"fastgwa", "mlm", "--mbgen", path_text(files.mbgen_), "--grm-sparse", "sparse",
                        "--pheno", pheno_text, "--out", "out"});
    // The sample file is rejected beside the non-BGEN sources.
    expect_usage_error("sample with bfile", extend(base_arguments("lr"), {"--sample", path_text(files.sample_)}));
    expect_usage_error("sample with mbfile",
                       {"fastgwa", "mlm", "--mbfile", "list.txt", "--sample", path_text(files.sample_),
                        "--grm-sparse", "sparse", "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("sample with pfile",
                       {"fastgwa", "lr", "--pfile", "pfile_prefix", "--sample", path_text(files.sample_),
                        "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("sample with bpfile",
                       {"fastgwa", "binary", "--bpfile", "bpfile_prefix", "--sample",
                        path_text(files.sample_), "--grm-sparse", "sparse", "--pheno", pheno_text,
                        "--out", "out"});
    expect_usage_error("sample with mpfile",
                       {"fastgwa", "exact", "--mpfile", path_text(files.mpfile_), "--sample",
                        path_text(files.sample_), "--grm-sparse", "sparse", "--pheno", pheno_text,
                        "--out", "out"});
    expect_usage_error("sample with mbpfile",
                       {"fastgwa", "exact", "--mbpfile", path_text(files.mbpfile_), "--sample",
                        path_text(files.sample_), "--grm-sparse", "sparse", "--pheno", pheno_text,
                        "--out", "out"});
    // The BGEN dosage compat options are rejected beside the non-BGEN
    // sources; they cannot affect those runs.
    expect_usage_error("hard-call-thresh with bfile",
                       extend(base_arguments("lr"), {"--hard-call-thresh", "0.8"}));
    expect_usage_error("dosage-call with bfile", extend(base_arguments("lr"), {"--dosage-call"}));
    expect_usage_error("hard-call-thresh with mbfile",
                       {"fastgwa", "mlm", "--mbfile", "list.txt", "--hard-call-thresh", "0.8",
                        "--grm-sparse", "sparse", "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("dosage-call with load-model bfile",
                       extend(base_arguments("load-model"), {"--dosage-call"}));
    // Exactly one source.
    expect_usage_error("two sources",
                       {"fastgwa", "lr", "--bfile", "data", "--bgen", path_text(files.bgen_), "--sample",
                        path_text(files.sample_), "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("no source", {"fastgwa", "lr", "--pheno", pheno_text, "--out", "out"});
    // The file spellings point at real files.
    expect_usage_error("missing bgen file",
                       {"fastgwa", "lr", "--bgen", "missing.bgen", "--sample", path_text(files.sample_),
                        "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("missing sample file", extend(base_arguments("mlm"), {"--bgen", path_text(files.bgen_),
                                                                             "--sample", "missing.txt"}));
    expect_usage_error("missing mpfile list",
                       {"fastgwa", "lr", "--mpfile", "missing.txt", "--pheno", pheno_text, "--out", "out"});
}

void check_no_filter() {
    // The defaults never inject the no-filter state.
    const cli::FastGwaParseResult defaults = parse(base_arguments("lr"));
    check(defaults.should_run_ && !defaults.command_.genotype_.no_filter_ &&
              !defaults.command_.genotype_.implicit_no_filter_,
          "no-filter: the defaults stay clean");
    // An explicit --maf 0 injects the legacy --nofilter.
    const cli::FastGwaParseResult maf_zero =
        parse(extend(base_arguments("lr"), {"--maf", "0"}));
    check(maf_zero.should_run_ && maf_zero.command_.input_.maf_ == 0.0 &&
              !maf_zero.command_.genotype_.no_filter_ && maf_zero.command_.genotype_.implicit_no_filter_,
          "no-filter: explicit --maf 0 injects the no-filter state: " + maf_zero.error_message_);
    // An explicit --geno 0 injects it too.
    const cli::FastGwaParseResult geno_zero =
        parse(extend(base_arguments("mlm"), {"--geno", "0"}));
    check(geno_zero.should_run_ && geno_zero.command_.genotype_.geno_ == 0.0 &&
              geno_zero.command_.genotype_.implicit_no_filter_,
          "no-filter: explicit --geno 0 injects the no-filter state: " + geno_zero.error_message_);
    // A nonzero explicit pair leaves the injection off.
    const cli::FastGwaParseResult nonzero =
        parse(extend(base_arguments("lr"), {"--maf", "0.01", "--geno", "0.02"}));
    check(nonzero.should_run_ && !nonzero.command_.genotype_.implicit_no_filter_,
          "no-filter: nonzero explicit values stay filtered");
    // The explicit spelling on its own.
    const cli::FastGwaParseResult explicit_flag =
        parse(extend(base_arguments("lr"), {"--nofilter"}));
    check(explicit_flag.should_run_ && explicit_flag.command_.genotype_.no_filter_ &&
              !explicit_flag.command_.genotype_.implicit_no_filter_,
          "no-filter: explicit --nofilter sets the flag only");
    // Both at once.
    const cli::FastGwaParseResult both = parse(extend(base_arguments("lr"), {"--nofilter", "--maf", "0"}));
    check(both.should_run_ && both.command_.genotype_.no_filter_ &&
              both.command_.genotype_.implicit_no_filter_,
          "no-filter: --nofilter and --maf 0 compose");
    // The injection works on load-model too, where the filters feed the
    // association loop.
    const cli::FastGwaParseResult load_zero =
        parse(extend(base_arguments("load-model"), {"--maf", "0"}));
    check(load_zero.should_run_ && load_zero.command_.genotype_.implicit_no_filter_,
          "no-filter: load-model --maf 0 injects the no-filter state");
    // The zero that the default max MAF pair produces is not explicit.
    const cli::FastGwaParseResult max_maf_only =
        parse(extend(base_arguments("lr"), {"--max-maf", "0.5"}));
    check(max_maf_only.should_run_ && !max_maf_only.command_.genotype_.implicit_no_filter_,
          "no-filter: --max-maf alone injects nothing");
}

void check_interaction_failures(const TempFiles& files) {
    // Spellings an action does not offer are unknown options; every
    // combination that cannot affect the selected workflow is rejected.
    const std::vector<std::pair<std::string, std::vector<std::string>>> rejected = {
        {"lr", {"--grm-sparse", "sparse"}},
        {"lr", {"--est-vg", "HE"}},
        {"lr", {"--ge", "0.3", "0.2"}},
        {"lr", {"--rel-only"}},
        {"lr", {"--save-residual"}},
        {"lr", {"--save-inv"}},
        {"lr", {"--load-inv", "inv"}},
        {"lr", {"--reml-detail"}},
        {"lr", {"--c-inf"}},
        {"lr", {"--c-inf-no-filter"}},
        {"lr", {"--cv-threshold", "0.2"}},
        {"lr", {"--tao-start", "0.1"}},
        {"lr", {"--force-gwa"}},
        {"lr", {"--h2-limit", "2.0"}},
        {"lr", {"--inverse", "cg"}},
        {"mlm", {"--save-inv"}},
        {"mlm", {"--inverse", "cg"}},
        {"mlm", {"--cv-threshold", "0.2"}},
        {"mlm", {"--tao-start", "0.1"}},
        {"exact", {"--save-residual"}},
        {"exact", {"--c-inf"}},
        {"exact", {"--c-inf-no-filter"}},
        {"exact", {"--cv-threshold", "0.2"}},
        {"exact", {"--tao-start", "0.1"}},
        {"binary", {"--save-residual"}},
        {"binary", {"--save-inv"}},
        {"binary", {"--load-inv", "inv"}},
        {"binary", {"--est-vg", "HE"}},
        {"binary", {"--ge", "0.3", "0.2"}},
        {"binary", {"--rel-only"}},
        {"binary", {"--force-gwa"}},
        {"binary", {"--h2-limit", "2.0"}},
        {"binary", {"--inverse", "cg"}},
        {"exact", {"--envir", "envir.txt"}},
        {"binary", {"--envir", "envir.txt"}},
        {"binary", {"--grid-size", "5"}},
        {"binary", {"--optimal-rho"}},
        {"binary", {"--no-sandwich"}},
        {"load-model", {"--pheno", "pheno.txt"}},
        {"load-model", {"--mpheno", "2"}},
        {"load-model", {"--qcovar", "qcovar.txt"}},
        {"load-model", {"--covar", "covar.txt"}},
        {"load-model", {"--rcovar", "rcovar.txt"}},
        {"load-model", {"--envir", "envir.txt"}},
        {"load-model", {"--covar-maxlevel", "10"}},
        {"load-model", {"--test-covar", "test_covar.txt"}},
        {"load-model", {"--grm-sparse", "sparse"}},
        {"load-model", {"--model-only"}},
        {"load-model", {"--save-residual"}},
        {"load-model", {"--save-inv"}},
        {"load-model", {"--load-inv", "inv"}},
        {"load-model", {"--save-pheno"}},
        {"load-model", {"--joint-covar"}},
        {"load-model", {"--force-gwa"}},
        {"load-model", {"--h2-limit", "2.0"}},
        {"load-model", {"--est-vg", "HE"}},
        {"load-model", {"--ge", "0.3", "0.2"}},
        {"load-model", {"--rel-only"}},
        {"load-model", {"--inverse", "cg"}},
        {"load-model", {"--reml-detail"}},
        {"load-model", {"--c-inf"}},
        {"load-model", {"--cv-threshold", "0.2"}},
        {"load-model", {"--tao-start", "0.1"}},
    };
    for (const auto& [action, extra] : rejected) {
        expect_usage_error(action + " rejects " + extra.front(), extend(base_arguments(action), extra));
    }
    // The fastGWA-GE controls need the environment file.
    expect_usage_error("grid-size without envir",
                       extend(base_arguments("mlm"), {"--grid-size", "5"}));
    expect_usage_error("optimal-rho without envir",
                       extend(base_arguments("exact"), {"--optimal-rho"}));
    expect_usage_error("no-sandwich without envir",
                       extend(base_arguments("lr"), {"--no-sandwich"}));
    expect_usage_error("grid-size below two",
                       extend(base_arguments("mlm"),
                              {"--envir", path_text(files.envir_), "--grid-size", "1"}));
    // Burden requires --set-list. A set-list alone is accepted for the legacy
    // no-op behavior; the GLMM load-model burden path is covered by artifacts.
    expect_usage_error("burden missing set list", extend(base_arguments("load-model"), {"--burden"}));
    const cli::FastGwaParseResult burden = parse(
        extend(base_arguments("load-model"), {"--burden", "--set-list", path_text(files.set_list_)}));
    check(burden.should_run_ && burden.command_.burden_test_, "load-model burden: valid GLMM grammar");
    check(burden.command_.set_list_file_ == path_text(files.set_list_), "load-model burden: set list mapping");
    // Required options per action.
    expect_usage_error("missing out", {"fastgwa", "lr", "--bfile", "data", "--pheno", pheno_text});
    expect_usage_error("missing pheno", {"fastgwa", "lr", "--bfile", "data", "--out", "out"});
    expect_usage_error("missing grm-sparse",
                       {"fastgwa", "mlm", "--bfile", "data", "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("missing model prefix",
                       {"fastgwa", "load-model", "--bfile", "data", "--out", "out"});
    // The action tree.
    expect_usage_error("no action", {"fastgwa", "--bfile", "data", "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("unknown action",
                       {"fastgwa", "joint", "--bfile", "data", "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("two actions",
                       {"fastgwa", "lr", "mlm", "--bfile", "data", "--pheno", pheno_text, "--out", "out"});
    expect_usage_error("lr positional junk", extend(base_arguments("lr"), {"junk"}));
    expect_usage_error("load-model second positional",
                       extend(base_arguments("load-model"), {"another_model"}));
    // Value rules of the typed options.
    expect_usage_error("mpheno zero", extend(base_arguments("lr"), {"--mpheno", "0"}));
    expect_usage_error("mpheno negative", extend(base_arguments("mlm"), {"--mpheno", "-1"}));
    expect_usage_error("max-maf below maf",
                       extend(base_arguments("lr"), {"--maf", "0.4", "--max-maf", "0.1"}));
    expect_usage_error("max-maf negative", extend(base_arguments("lr"), {"--max-maf", "-0.5"}));
    expect_usage_error("seed negative", extend(base_arguments("lr"), {"--seed", "-1"}));
    expect_usage_error("seed above uint32", extend(base_arguments("lr"), {"--seed", "4294967296"}));
    expect_usage_error("seed not a number", extend(base_arguments("lr"), {"--seed", "x"}));
    expect_usage_error("inverse unknown method",
                       extend(base_arguments("exact"), {"--inverse", "svd"}));
    expect_usage_error("est-vg unknown method",
                       extend(base_arguments("mlm"), {"--est-vg", "BOLT"}));
    expect_usage_error("threads zero", extend(base_arguments("lr"), {"--threads", "0"}));
    expect_usage_error("threads above ceiling", extend(base_arguments("lr"), {"--threads", "1001"}));
    expect_usage_error("chr zero", extend(base_arguments("lr"), {"--chr", "0"}));
    expect_usage_error("autosome-num zero", extend(base_arguments("lr"), {"--autosome-num", "0"}));
    expect_usage_error("missing keep file", extend(base_arguments("lr"), {"--keep", "missing.txt"}));
}

void check_value_errors(const TempFiles& files) {
    // NaN/Inf rejection for every explicitly given real and real list,
    // parameterized over the flag and the action that offers it.
    const std::vector<std::pair<std::string, std::vector<std::string>>> nan_inf_cases = {
        {"lr", {"--maf", "nan"}},
        {"lr", {"--maf", "inf"}},
        {"lr", {"--maf", "-inf"}},
        {"lr", {"--max-maf", "nan"}},
        {"lr", {"--max-maf", "inf"}},
        {"lr", {"--max-maf", "-inf"}},
        {"lr", {"--geno", "nan"}},
        {"lr", {"--geno", "inf"}},
        {"lr", {"--info", "nan"}},
        {"lr", {"--info", "-inf"}},
        {"lr", {"--dc", "nan"}},
        {"lr", {"--dc", "inf"}},
        {"lr", {"--hard-call-thresh", "nan"}},
        {"lr", {"--hard-call-thresh", "inf"}},
        {"lr", {"--h2-limit", "nan"}},
        {"lr", {"--h2-limit", "-inf"}},
        {"mlm", {"--h2-limit", "nan"}},
        {"mlm", {"--ge", "nan", "0.2"}},
        {"mlm", {"--ge", "0.3", "nan"}},
        {"mlm", {"--ge", "inf", "inf"}},
        {"exact", {"--ge", "0.3", "-inf"}},
        {"binary", {"--cv-threshold", "nan"}},
        {"binary", {"--cv-threshold", "inf"}},
        {"binary", {"--cv-threshold", "0"}},
        {"binary", {"--cv-threshold", "-0.1"}},
        {"binary", {"--tao-start", "nan"}},
        {"binary", {"--tao-start", "-inf"}},
        {"binary", {"--tao-start", "-0.5"}},
        {"load-model", {"--maf", "nan"}},
        {"load-model", {"--max-maf", "nan"}},
        {"load-model", {"--geno", "nan"}},
        {"load-model", {"--info", "nan"}},
        {"load-model", {"--dc", "nan"}},
    };
    for (const auto& [action, extra] : nan_inf_cases) {
        expect_usage_error(action + " rejects " + extra.front() + " " + extra.back(),
                           extend(base_arguments(action), extra));
    }
    // The --hard-call-thresh value rules are only reachable on a BGEN input.
    const std::vector<std::vector<std::string>> bgen_nan_cases = {
        {"--hard-call-thresh", "nan"},
        {"--hard-call-thresh", "inf"},
        {"--hard-call-thresh", "1.5"},
        {"--hard-call-thresh", "-0.5"},
    };
    for (const std::vector<std::string>& extra : bgen_nan_cases) {
        expect_usage_error("lr bgen rejects " + extra.front() + " " + extra.back(),
                           extend(bgen_arguments("lr", files), extra));
    }
    // The CLI11 ranges of the shared and family filters, plus the typed
    // post-checks with no CLI11 range.
    const std::vector<std::pair<std::string, std::vector<std::string>>> range_cases = {
        {"lr", {"--maf", "0.6"}},
        {"lr", {"--max-maf", "0.6"}},
        {"lr", {"--max-maf", "-0.1"}},
        {"lr", {"--geno", "1.5"}},
        {"lr", {"--info", "-0.5"}},
        {"lr", {"--dc", "1.5"}},
        {"lr", {"--dc", "-1.5"}},
        {"lr", {"--covar-maxlevel", "0"}},
        {"mlm", {"--covar-maxlevel", "0"}},
        {"load-model", {"--geno", "-0.1"}},
    };
    for (const auto& [action, extra] : range_cases) {
        expect_usage_error(action + " rejects " + extra.front() + " " + extra.back(),
                           extend(base_arguments(action), extra));
    }
    // The accepted real spellings with valid values stay parseable; the
    // explicit zeros inject the no-filter state.
    const cli::FastGwaParseResult accepted =
        parse(extend(base_arguments("mlm"),
                     {"--maf", "0", "--geno", "0", "--h2-limit", "0.5", "--ge", "0", "0",
                      "--dc", "-1"}));
    check(accepted.should_run_,
          "value rules: zero values parse: " + accepted.error_message_);
    check(accepted.command_.input_.maf_ == 0.0 && accepted.command_.genotype_.geno_ == 0.0,
          "value rules: explicit zeros map");
    check(accepted.command_.genotype_.implicit_no_filter_,
          "value rules: the explicit zeros inject the no-filter state");
    check(accepted.command_.modifiers_.ge_.size() == 2 && accepted.command_.modifiers_.ge_[0] == 0.0 &&
              accepted.command_.modifiers_.ge_[1] == 0.0,
          "value rules: the zero ge pair maps");
    // The BGEN compat options with their boundary values on a BGEN input.
    const cli::FastGwaParseResult bgen_accepted =
        parse(extend(bgen_arguments("mlm", files), {"--hard-call-thresh", "0", "--dosage-call"}));
    check(bgen_accepted.should_run_,
          "value rules: bgen boundary values parse: " + bgen_accepted.error_message_);
    check(bgen_accepted.command_.genotype_.hard_call_thresh_ == 0.0 &&
              bgen_accepted.command_.genotype_.dosage_call_,
          "value rules: the bgen compat values map");
}

void check_legacy_rejections() {
    // The obsolete triggers, the legacy modifier spellings and the legacy
    // no-ops are unknown options, not warnings.
    const std::vector<std::vector<std::string>> spellings = {
        {"--fastGWA"},
        {"--fastGWA-gram"},
        {"--fastGWA-lr"},
        {"--fastGWA-mlm"},
        {"--fastGWA-mlm-exact"},
        {"--fastGWA-mlm-binary"},
        {"--save-fastGWA-mlm-residual"},
        {"--noSandwich"},
        {"--cg"},
        {"--ldlt"},
        {"--llt"},
        {"--pardiso"},
        {"--tcg"},
        {"--lscg"},
        {"--inv-t1"},
        {"--no-marker"},
        {"--gwa-no-constrain"},
        {"--dosage", "dose.txt", "info.txt"},
        {"--dosage"},
    };
    for (const std::vector<std::string>& spelling : spellings) {
        expect_usage_error("lr rejects " + spelling.front(), extend(base_arguments("lr"), spelling));
    }
    for (const std::vector<std::string>& spelling :
         {std::vector<std::string>{"--fastGWA-mlm"}, std::vector<std::string>{"--no-marker"},
          std::vector<std::string>{"--dosage"}}) {
        expect_usage_error("mlm rejects " + spelling.front(), extend(base_arguments("mlm"), spelling));
    }
    expect_usage_error("load-model rejects --dosage",
                       extend(base_arguments("load-model"), {"--dosage", "dose.txt", "info.txt"}));
    // The undeclared internal spelling: --filter-sex is never part of the
    // raw fastGWA surface (the legacy parser only injects it for the
    // freqx/sum-geno-x flows), so it must be rejected like any unknown flag.
    for (const std::string& action : {"lr", "mlm", "binary", "load-model"}) {
        expect_usage_error(action + " rejects --filter-sex",
                           extend(base_arguments(action), {"--filter-sex"}));
    }
    expect_usage_error("unknown option", extend(base_arguments("lr"), {"--nope"}));
}

void check_help() {
    const cli::FastGwaParseResult root = parse({"fastgwa", "--help"});
    check(!root.should_run_ && root.exit_code_ == 0, "root help: exit code 0 expected");
    check(!root.help_text_.empty(), "root help: help text expected");
    check(root.help_text_.find("lr") != std::string::npos, "root help: mentions the lr action");
    check(root.help_text_.find("mlm") != std::string::npos, "root help: mentions the mlm action");
    check(root.help_text_.find("exact") != std::string::npos, "root help: mentions the exact action");
    check(root.help_text_.find("binary") != std::string::npos, "root help: mentions the binary action");
    check(root.help_text_.find("load-model") != std::string::npos,
          "root help: mentions the load-model action");
    check(root.help_text_.find("--fastGWA") == std::string::npos,
          "root help: no legacy trigger spellings");

    const cli::FastGwaParseResult lr = parse({"fastgwa", "lr", "--help"});
    check(!lr.should_run_ && lr.exit_code_ == 0, "lr help: exit code 0 expected");
    check(lr.help_text_.find("--bfile") != std::string::npos, "lr help: lists --bfile");
    check(lr.help_text_.find("--mbfile") != std::string::npos, "lr help: lists --mbfile");
    check(lr.help_text_.find("--bgen") != std::string::npos, "lr help: lists --bgen");
    check(lr.help_text_.find("--mbgen") != std::string::npos, "lr help: lists --mbgen");
    check(lr.help_text_.find("--pfile") != std::string::npos, "lr help: lists --pfile");
    check(lr.help_text_.find("--bpfile") != std::string::npos, "lr help: lists --bpfile");
    check(lr.help_text_.find("--mpfile") != std::string::npos, "lr help: lists --mpfile");
    check(lr.help_text_.find("--mbpfile") != std::string::npos, "lr help: lists --mbpfile");
    check(lr.help_text_.find("--sample") != std::string::npos, "lr help: lists --sample");
    check(lr.help_text_.find("--geno") != std::string::npos, "lr help: lists --geno");
    check(lr.help_text_.find("--info") != std::string::npos, "lr help: lists --info");
    check(lr.help_text_.find("--dc ") != std::string::npos, "lr help: lists --dc");
    check(lr.help_text_.find("--hard-call-thresh") != std::string::npos,
          "lr help: lists --hard-call-thresh");
    check(lr.help_text_.find("--dosage-call") != std::string::npos, "lr help: lists --dosage-call");
    check(lr.help_text_.find("--nofilter") != std::string::npos, "lr help: lists --nofilter");
    check(lr.help_text_.find("--pheno") != std::string::npos, "lr help: lists --pheno");
    check(lr.help_text_.find("--mpheno") != std::string::npos, "lr help: lists --mpheno");
    check(lr.help_text_.find("--qcovar") != std::string::npos, "lr help: lists --qcovar");
    check(lr.help_text_.find("--covar") != std::string::npos, "lr help: lists --covar");
    check(lr.help_text_.find("--rcovar") != std::string::npos, "lr help: lists --rcovar");
    check(lr.help_text_.find("--covar-maxlevel") != std::string::npos, "lr help: lists --covar-maxlevel");
    check(lr.help_text_.find("--test-covar") != std::string::npos, "lr help: lists --test-covar");
    check(lr.help_text_.find("--envir") != std::string::npos, "lr help: lists --envir");
    check(lr.help_text_.find("--no-sandwich") != std::string::npos, "lr help: lists --no-sandwich");
    check(lr.help_text_.find("--model-only") != std::string::npos, "lr help: lists --model-only");
    check(lr.help_text_.find("--save-pheno") != std::string::npos, "lr help: lists --save-pheno");
    check(lr.help_text_.find("--joint-covar") != std::string::npos, "lr help: lists --joint-covar");
    check(lr.help_text_.find("--seed") != std::string::npos, "lr help: lists --seed");
    check(lr.help_text_.find("--save-bin") != std::string::npos, "lr help: lists --save-bin");
    check(lr.help_text_.find("--keep") != std::string::npos, "lr help: lists --keep");
    check(lr.help_text_.find("--out") != std::string::npos, "lr help: lists --out");
    check(lr.help_text_.find("--threads") != std::string::npos, "lr help: lists --threads");
    // The spellings lr does not offer stay out of the help.
    check(lr.help_text_.find("--grm-sparse") == std::string::npos, "lr help: no --grm-sparse");
    check(lr.help_text_.find("--est-vg") == std::string::npos, "lr help: no --est-vg");
    check(lr.help_text_.find("--rel-only") == std::string::npos, "lr help: no --rel-only");
    check(lr.help_text_.find("--load-inv") == std::string::npos, "lr help: no --load-inv");
    check(lr.help_text_.find("--save-residual") == std::string::npos, "lr help: no --save-residual");
    check(lr.help_text_.find("--save-inv") == std::string::npos, "lr help: no --save-inv");
    check(lr.help_text_.find("--reml-detail") == std::string::npos, "lr help: no --reml-detail");
    check(lr.help_text_.find("--c-inf") == std::string::npos, "lr help: no --c-inf");
    check(lr.help_text_.find("--cv-threshold") == std::string::npos, "lr help: no --cv-threshold");
    check(lr.help_text_.find("--tao-start") == std::string::npos, "lr help: no --tao-start");
    check(lr.help_text_.find("--force-gwa") == std::string::npos, "lr help: no --force-gwa");
    check(lr.help_text_.find("--h2-limit") == std::string::npos, "lr help: no --h2-limit");
    check(lr.help_text_.find("--inverse") == std::string::npos, "lr help: no --inverse");
    check(lr.help_text_.find("--filter-sex") == std::string::npos,
          "lr help: no undeclared --filter-sex");
    check(lr.help_text_.find("--noSandwich") == std::string::npos, "lr help: no legacy --noSandwich");
    // The shared --keep is registered exactly once.
    check(lr.help_text_.find("--keep") == lr.help_text_.rfind("--keep"), "lr help: --keep appears once");

    const cli::FastGwaParseResult mlm = parse({"fastgwa", "mlm", "--help"});
    check(!mlm.should_run_ && mlm.exit_code_ == 0, "mlm help: exit code 0 expected");
    check(mlm.help_text_.find("--grm-sparse") != std::string::npos, "mlm help: lists --grm-sparse");
    check(mlm.help_text_.find("--save-residual") != std::string::npos, "mlm help: lists --save-residual");
    check(mlm.help_text_.find(".fastGWA.fastGWA.residual") != std::string::npos,
          "mlm help: save-residual names the doubled legacy suffix");
    check(mlm.help_text_.find("--est-vg") != std::string::npos, "mlm help: lists --est-vg");
    check(mlm.help_text_.find("--ge ") != std::string::npos, "mlm help: lists --ge");
    check(mlm.help_text_.find("--rel-only") != std::string::npos, "mlm help: lists --rel-only");
    check(mlm.help_text_.find("--load-inv") != std::string::npos, "mlm help: lists --load-inv");
    check(mlm.help_text_.find("--reml-detail") != std::string::npos, "mlm help: lists --reml-detail");
    check(mlm.help_text_.find("--c-inf") != std::string::npos, "mlm help: lists --c-inf");
    check(mlm.help_text_.find("--c-inf-no-filter") != std::string::npos,
          "mlm help: lists --c-inf-no-filter");
    check(mlm.help_text_.find("--grid-size") != std::string::npos, "mlm help: lists --grid-size");
    check(mlm.help_text_.find("--optimal-rho") != std::string::npos, "mlm help: lists --optimal-rho");
    check(mlm.help_text_.find("--force-gwa") != std::string::npos, "mlm help: lists --force-gwa");
    check(mlm.help_text_.find("--h2-limit") != std::string::npos, "mlm help: lists --h2-limit");
    check(mlm.help_text_.find("--save-fastGWA-mlm-residual") == std::string::npos,
          "mlm help: no legacy residual spelling");
    check(mlm.help_text_.find("--save-inv") == std::string::npos, "mlm help: no --save-inv");
    check(mlm.help_text_.find("--inverse") == std::string::npos, "mlm help: no --inverse");
    check(mlm.help_text_.find("--cv-threshold") == std::string::npos, "mlm help: no --cv-threshold");
    check(mlm.help_text_.find("--tao-start") == std::string::npos, "mlm help: no --tao-start");

    const cli::FastGwaParseResult exact = parse({"fastgwa", "exact", "--help"});
    check(!exact.should_run_ && exact.exit_code_ == 0, "exact help: exit code 0 expected");
    check(exact.help_text_.find("--save-inv") != std::string::npos, "exact help: lists --save-inv");
    check(exact.help_text_.find("--inverse") != std::string::npos, "exact help: lists --inverse");
    check(exact.help_text_.find("--force-gwa") != std::string::npos, "exact help: lists --force-gwa");
    check(exact.help_text_.find("--h2-limit") != std::string::npos, "exact help: lists --h2-limit");
    check(exact.help_text_.find("--save-residual") == std::string::npos,
          "exact help: no --save-residual");
    check(exact.help_text_.find("--c-inf") == std::string::npos, "exact help: no --c-inf");
    check(exact.help_text_.find("--envir") == std::string::npos,
          "exact help: no crashing legacy --envir combination");

    const cli::FastGwaParseResult binary = parse({"fastgwa", "binary", "--help"});
    check(!binary.should_run_ && binary.exit_code_ == 0, "binary help: exit code 0 expected");
    check(binary.help_text_.find("--cv-threshold") != std::string::npos,
          "binary help: lists --cv-threshold");
    check(binary.help_text_.find("--tao-start") != std::string::npos, "binary help: lists --tao-start");
    check(binary.help_text_.find("--c-inf") != std::string::npos, "binary help: lists --c-inf");
    check(binary.help_text_.find("--envir") == std::string::npos, "binary help: no --envir");
    check(binary.help_text_.find("--est-vg") == std::string::npos, "binary help: no --est-vg");
    check(binary.help_text_.find("--grid-size") == std::string::npos, "binary help: no --grid-size");
    check(binary.help_text_.find("--no-sandwich") == std::string::npos, "binary help: no --no-sandwich");
    check(binary.help_text_.find("--force-gwa") == std::string::npos, "binary help: no --force-gwa");
    check(binary.help_text_.find("--h2-limit") == std::string::npos, "binary help: no --h2-limit");
    check(binary.help_text_.find("--inverse") == std::string::npos, "binary help: no --inverse");

    const cli::FastGwaParseResult load_model = parse({"fastgwa", "load-model", "--help"});
    check(!load_model.should_run_ && load_model.exit_code_ == 0, "load-model help: exit code 0 expected");
    check(load_model.help_text_.find("model-prefix") != std::string::npos,
          "load-model help: lists the model prefix");
    check(load_model.help_text_.find("--no-sandwich") != std::string::npos,
          "load-model help: lists --no-sandwich");
    check(load_model.help_text_.find("--burden") != std::string::npos,
          "load-model help: lists --burden");
    check(load_model.help_text_.find("--set-list") != std::string::npos,
          "load-model help: lists --set-list");
    check(load_model.help_text_.find("--seed") != std::string::npos, "load-model help: lists --seed");
    // The model-embedded options stay out of the help.
    check(load_model.help_text_.find("--pheno") == std::string::npos, "load-model help: no --pheno");
    check(load_model.help_text_.find("--mpheno") == std::string::npos, "load-model help: no --mpheno");
    check(load_model.help_text_.find("--grm-sparse") == std::string::npos,
          "load-model help: no --grm-sparse");
    check(load_model.help_text_.find("--model-only") == std::string::npos,
          "load-model help: no --model-only");
    check(load_model.help_text_.find("--h2-limit") == std::string::npos,
          "load-model help: no --h2-limit");
    check(load_model.help_text_.find("--force-gwa") == std::string::npos,
          "load-model help: no --force-gwa");
    check(load_model.help_text_.find("--inverse") == std::string::npos,
          "load-model help: no --inverse");
    check(load_model.help_text_.find("--save-residual") == std::string::npos,
          "load-model help: no --save-residual");

    const cli::FastGwaParseResult short_flag = parse({"fastgwa", "lr", "-h"});
    check(!short_flag.should_run_ && short_flag.exit_code_ == 0, "lr -h: exit code 0 expected");

    // Help short-circuits the required options.
    const cli::FastGwaParseResult bare_lr = parse({"fastgwa", "lr", "--help"});
    check(!bare_lr.should_run_ && bare_lr.exit_code_ == 0, "bare lr help: exit code 0 expected");
    const cli::FastGwaParseResult bare_load = parse({"fastgwa", "load-model", "--help"});
    check(!bare_load.should_run_ && bare_load.exit_code_ == 0,
          "bare load-model help: exit code 0 expected");
    check(bare_load.help_text_.find("--bgen") != std::string::npos,
          "bare load-model help: lists --bgen");
}

} // namespace

int main() {
    TempFiles files;
    pheno_text = path_text(files.pheno_);
    check_defaults();
    check_actions();
    check_explicit_mapping(files);
    check_input_sources(files);
    check_no_filter();
    check_interaction_failures(files);
    check_value_errors(files);
    check_legacy_rejections();
    check_help();

    if (failures != 0) {
        std::cerr << failures << " fastgwa CLI parser check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "fastgwa CLI parser checks passed" << std::endl;
    return 0;
}
