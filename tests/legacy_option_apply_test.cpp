#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/Logger.h"

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

int failures = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    ++failures;
    return false;
}

class Capture {
  public:
    Capture() : previous_(std::cout.rdbuf(output_.rdbuf())) {
    }
    ~Capture() {
        std::cout.flush();
        std::cout.rdbuf(previous_);
    }
    std::string str() const {
        return output_.str();
    }

  private:
    std::ostringstream output_;
    std::streambuf* previous_;
};

template <typename Callback>
std::string capture_output(Callback callback) {
    Capture capture;
    callback();
    return capture.str();
}

class TempDirectory {
  public:
    TempDirectory() {
        const auto base = std::filesystem::temp_directory_path();
        const auto stamp =
            std::chrono::high_resolution_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; attempt++) {
            path_ = base / ("gcta_legacy_apply_test_" + std::to_string(stamp) + "_" +
                            std::to_string(attempt));
            if (std::filesystem::create_directory(path_)) return;
        }
        path_.clear();
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path_, error);
    }
    bool valid() const {
        return !path_.empty();
    }
    const std::filesystem::path& path() const {
        return path_;
    }

  private:
    std::filesystem::path path_;
};

cli::ParsedOption make_option(cli::LegacyOptionId id, const char* flag,
                              std::vector<std::string> values = {}) {
    return {static_cast<cli::OptionId>(id), flag, std::move(values), 1};
}

std::string strip_ansi(std::string text) {
    std::string stripped;
    stripped.reserve(text.size());
    for (std::size_t index = 0; index < text.size(); ++index) {
        if (text[index] == '\033' && index + 1 < text.size() &&
            text[index + 1] == '[') {
            index += 2;
            while (index < text.size() &&
                   !(text[index] >= '@' && text[index] <= '~')) {
                ++index;
            }
            continue;
        }
        stripped.push_back(text[index]);
    }
    return stripped;
}

void expect_invalid_argument(const std::function<void()>& action,
                             const std::string& expected,
                             const std::string& label) {
    try {
        action();
    } catch (const std::invalid_argument& error) {
        check(std::string(error.what()) == expected,
              label + " message is \"" + error.what() + "\", expected \"" +
                  expected + "\"");
        return;
    } catch (const std::exception& error) {
        check(false, label + " threw " + error.what() +
                         " instead of std::invalid_argument");
        return;
    }
    check(false, label + " did not throw");
}

#ifndef _WIN32

bool expect_fatal(const std::function<void()>& action,
                  const std::string& expected, const std::string& label) {
    const std::filesystem::path path =
        std::filesystem::temp_directory_path() /
        ("gcta_legacy_apply_" + std::to_string(getpid()) + "_" + label + ".out");
    std::cout.flush();
    std::cerr.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        if (!freopen(path.c_str(), "w", stderr)) _exit(2);
        try {
            action();
        } catch (...) {
            _exit(3);
        }
        _exit(0);
    }
    int status = 0;
    if (waitpid(child, &status, 0) != child) {
        return check(false, "could not wait for " + label);
    }
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)),
                               std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    if (!check(WIFEXITED(status), label + " did not exit normally")) return false;
    if (!check(WEXITSTATUS(status) == EXIT_FAILURE,
               label + " exited with " + std::to_string(WEXITSTATUS(status)) +
                   ", expected " + std::to_string(EXIT_FAILURE))) {
        return false;
    }
    const std::string stripped = strip_ansi(contents);
    if (stripped.find(expected) != std::string::npos &&
        stripped.find("An error occurs, please check the options or data") !=
            std::string::npos) {
        return true;
    }
    std::cerr << label << " diagnostic differs\nexpected to contain:\n["
              << expected << "]\nactual:\n[" << stripped << "]" << std::endl;
    return false;
}

#endif

void test_simulation_valid(const std::filesystem::path& directory) {
    cli::LegacySimulationOptions options;
    check(std::isfinite(options.simu_seed_),
          "simulation constructor did not initialize the seed");

    cli::apply_legacy_simulation_option(
        options, make_option(cli::LegacyOptionId::SimuQt, "--simu-qt"));
    check(options.simu_qt_flag_, "--simu-qt did not set its flag");

    std::string output = capture_output([&] {
        cli::apply_legacy_simulation_option(
            options, make_option(cli::LegacyOptionId::SimuCc, "--simu-cc",
                                 {"12", "34"}));
    });
    check(options.simu_cc_ && options.simu_case_num_ == 12 &&
              options.simu_control_num_ == 34,
          "--simu-cc did not store the case and control counts");
    check(output == "--simu-cc 12 34\n", "--simu-cc printed \"" + output + "\"");

    cli::apply_legacy_simulation_option(
        options, make_option(cli::LegacyOptionId::SimuRep, "--simu-rep", {"5"}));
    check(options.simu_rep_ == 5, "--simu-rep did not store its value");

    cli::apply_legacy_simulation_option(
        options, make_option(cli::LegacyOptionId::SimuHsq, "--simu-hsq", {"0.5"}));
    check(options.simu_h2_ == 0.5, "--simu-hsq did not store its value");

    cli::apply_legacy_simulation_option(
        options, make_option(cli::LegacyOptionId::SimuK, "--simu-k", {"0.01"}));
    check(options.simu_k_ == 0.01, "--simu-k did not store its value");

    const std::filesystem::path causal_path = directory / "causal.txt";
    std::ofstream(causal_path) << "rs1 0.1\n";
    cli::apply_legacy_simulation_option(
        options, make_option(cli::LegacyOptionId::SimuCausalLoci,
                             "--simu-causal-loci",
                             {causal_path.string()}));
    check(options.simu_causal_ == causal_path.string(),
          "--simu-causal-loci did not store its file");

    cli::apply_legacy_simulation_option(options,
                                        make_option(cli::LegacyOptionId::SimuEmbayesb,
                                                    "--simu-embayesb"));
    check(options.simu_emb_flag_, "--simu-embayesb did not set its flag");

    cli::apply_legacy_simulation_option(
        options, make_option(cli::LegacyOptionId::SimuOuputCausal,
                             "--simu-output-causal"));
    check(options.simu_output_causal_,
          "--simu-output-causal did not set its flag");

    cli::apply_legacy_simulation_option(
        options,
        make_option(cli::LegacyOptionId::SimuSeed, "--simu-seed", {"101.5"}));
    check(options.simu_seed_ == 101.5, "--simu-seed did not store its value");

    cli::apply_legacy_simulation_option(
        options,
        make_option(cli::LegacyOptionId::SimuEffMod, "--simu-eff-mod", {"1"}));
    check(options.simu_eff_mod_ == 1, "--simu-eff-mod did not store its value");

    const std::filesystem::path hapmap_path = directory / "hapmap.txt";
    cli::apply_legacy_simulation_option(
        options, make_option(cli::LegacyOptionId::HapmapGenetDst,
                             "--hapmap-genet-dst", {hapmap_path.string()}));
    check(options.hapmap_genet_dst_ &&
              options.hapmap_genet_dst_file_ == hapmap_path.string(),
          "--hapmap-genet-dst did not store its file");
}

void test_general_valid() {
    cli::LegacyGeneralOptions options;
    check(options.thread_num_ > 0,
          "general constructor did not read the OpenMP thread count");

    std::string output = capture_output([&] {
        cli::apply_legacy_general_option(
            options,
            make_option(cli::LegacyOptionId::ThreadNum, "--thread-num", {"4"}));
    });
    check(options.thread_num_ == 4, "--thread-num did not store its value");
    check(output == "--thread-num 4\n", "--thread-num printed \"" + output + "\"");

    output = capture_output([&] {
        cli::apply_legacy_general_option(
            options,
            make_option(cli::LegacyOptionId::Threads, "--threads", {"7"}));
    });
    check(options.thread_num_ == 7, "--threads did not store its value");
    check(output == "--threads 7\n", "--threads printed \"" + output + "\"");

    cli::apply_legacy_general_option(
        options, make_option(cli::LegacyOptionId::RawFiles, "--raw-files",
                             {"raw.txt"}));
    check(options.raw_filename_file_ == "raw.txt",
          "--raw-files did not store its file");

    cli::apply_legacy_general_option(
        options, make_option(cli::LegacyOptionId::RawSummary, "--raw-summary",
                             {"summary.txt"}));
    check(options.raw_summary_file_ == "summary.txt",
          "--raw-summary did not store its file");

    cli::apply_legacy_general_option(
        options, make_option(cli::LegacyOptionId::GenCall, "--gencall", {"0.5"}));
    check(options.gc_cutoff_ == 0.5, "--gencall did not store its value");
}

void test_cojo_valid(const std::filesystem::path& directory) {
    cli::LegacyCojoOptions options;

    const std::filesystem::path summary_path = directory / "summary.txt";
    std::ofstream(summary_path) << "SNP A1 A2 freq b se p N\n";
    cli::apply_legacy_cojo_option(
        options, make_option(cli::LegacyOptionId::CojoFile, "--cojo-file",
                             {summary_path.string()}));
    check(options.massoc_file_ == summary_path.string(),
          "--cojo-file did not store its file");

    cli::apply_legacy_cojo_option(
        options, make_option(cli::LegacyOptionId::CojoSlct, "--cojo-slct"));
    check(options.massoc_slct_flag_ && options.massoc_mld_slct_alg_ == 0,
          "--cojo-slct did not select the stepwise algorithm");

    options = cli::LegacyCojoOptions{};
    cli::apply_legacy_cojo_option(options, make_option(cli::LegacyOptionId::CojoStepwise,
                                                       "--cojo-stepwise"));
    check(options.massoc_slct_flag_ && options.massoc_mld_slct_alg_ == 0,
          "--cojo-stepwise did not select the stepwise algorithm");

    cli::apply_legacy_cojo_option(options, make_option(cli::LegacyOptionId::CojoForward,
                                                       "--cojo-forward"));
    check(options.massoc_slct_flag_ && options.massoc_mld_slct_alg_ == 1,
          "--cojo-forward did not select the forward algorithm");

    cli::apply_legacy_cojo_option(options, make_option(cli::LegacyOptionId::CojoBackward,
                                                       "--cojo-backward"));
    check(options.massoc_slct_flag_ && options.massoc_mld_slct_alg_ == 2,
          "--cojo-backward did not select the backward algorithm");

    cli::apply_legacy_cojo_option(
        options, make_option(cli::LegacyOptionId::CojoTopSnps, "--cojo-top-SNPs",
                             {"5"}));
    check(options.massoc_top_snps_ == 5,
          "--cojo-top-SNPs did not store its value");

    cli::apply_legacy_cojo_option(options, make_option(cli::LegacyOptionId::CojoActualGeno,
                                                       "--cojo-actual-geno"));
    check(!options.massoc_actual_geno_flag_,
          "--cojo-actual-geno did not disable its flag");

    cli::apply_legacy_cojo_option(
        options, make_option(cli::LegacyOptionId::CojoP, "--cojo-p", {"0.01"}));
    check(options.massoc_p_ == 0.01, "--cojo-p did not store its value");

    cli::apply_legacy_cojo_option(
        options, make_option(cli::LegacyOptionId::RestrictOutputPC,
                             "--cojo-restrict-pc", {"0.05"}));
    check(options.massoc_out_p_thresh_ == 0.05,
          "--cojo-restrict-pc did not store its value");

    cli::apply_legacy_cojo_option(
        options, make_option(cli::LegacyOptionId::CojoCollinear,
                             "--cojo-collinear", {"0.5"}));
    check(options.massoc_collinear_ == 0.5,
          "--cojo-collinear did not store its value");

    cli::apply_legacy_cojo_option(
        options,
        make_option(cli::LegacyOptionId::CojoWind, "--cojo-wind", {"100"}));
    check(options.massoc_wind_ == 100000,
          "--cojo-wind did not convert kilobases to bases");

    cli::apply_legacy_cojo_option(
        options, make_option(cli::LegacyOptionId::CojoJoint, "--cojo-joint"));
    check(options.massoc_joint_flag_, "--cojo-joint did not set its flag");

    cli::apply_legacy_cojo_option(
        options,
        make_option(cli::LegacyOptionId::CojoCond, "--cojo-cond", {"cond.txt"}));
    check(options.massoc_cond_snplist_ == "cond.txt",
          "--cojo-cond did not store its file");

    cli::apply_legacy_cojo_option(
        options, make_option(cli::LegacyOptionId::CojoGc, "--cojo-gc"));
    check(options.massoc_gc_flag_ && options.massoc_gc_val_ == -1,
          "--cojo-gc without a value did not use the default value");

    cli::apply_legacy_cojo_option(
        options, make_option(cli::LegacyOptionId::CojoGc, "--cojo-gc", {"2"}));
    check(options.massoc_gc_val_ == 2, "--cojo-gc did not store its value");

    cli::apply_legacy_cojo_option(
        options,
        make_option(cli::LegacyOptionId::CojoSblup, "--cojo-sblup", {"150"}));
    check(options.massoc_sblup_flag_ && options.massoc_sblup_fac_ == 150,
          "--cojo-sblup did not store its value");
}

void test_bat_valid(const std::filesystem::path& directory) {
    cli::LegacyBatOptions options;
    cli::LegacyGeneralOptions general;

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::FastBatWriteSnpset,
                    "--fastBAT-write-snpset"));
    check(options.sbat_write_snpset_,
          "--fastBAT-write-snpset did not set its flag");

    const std::filesystem::path first = directory / "bat.txt";
    std::ofstream(first) << "SNP b se p\n";
    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::FastBat, "--fastBAT",
                    {first.string()}));
    check(options.sbat_s_assoc_file_ == first.string(),
          "--fastBAT did not store its file");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::FastBatGeneList, "--fastBAT-gene-list",
                    {first.string()}));
    check(options.sbat_g_anno_file_ == first.string(),
          "--fastBAT-gene-list did not store its file");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::FastBatSetList, "--fastBAT-set-list",
                    {first.string()}));
    check(options.sbat_snpset_file_ == first.string(),
          "--fastBAT-set-list did not store its file");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::FastBatWind, "--fastBAT-wind", {"10"}));
    check(options.sbat_wind_ == 10000,
          "--fastBAT-wind did not convert kilobases to bases");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::FastBatSeg, "--fastBAT-seg"));
    check(options.sbat_seg_flag_ && general.thread_flag_ &&
              options.sbat_seg_size_ == 100000,
          "--fastBAT-seg without a value did not use the default size");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::FastBatSeg, "--fastBAT-seg", {"50"}));
    check(options.sbat_seg_size_ == 50000,
          "--fastBAT-seg did not convert kilobases to bases");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::MBatSvdGamma, "--mBAT-svd-gamma",
                    {"0.9"}));
    check(options.mbat_svd_gamma_ == 0.9,
          "--mBAT-svd-gamma did not store its value");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::MBatWriteSnpset,
                    "--mBAT-write-snpset"));
    check(options.mbat_write_snpset_,
          "--mBAT-write-snpset did not set its flag");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::MBatPrintAllP, "--mBAT-print-all-p"));
    check(options.mbat_print_all_p_,
          "--mBAT-print-all-p did not set its flag");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::MBatCombo, "--mBAT-combo",
                    {first.string()}));
    check(options.mbat_s_assoc_file_ == first.string(),
          "--mBAT-combo did not store its file");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::MBatGeneList, "--mBAT-gene-list",
                    {first.string()}));
    check(options.mbat_g_anno_file_ == first.string(),
          "--mBAT-gene-list did not store its file");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::MBatSetList, "--mBAT-set-list",
                    {first.string()}));
    check(options.mbat_snpset_file_ == first.string(),
          "--mBAT-set-list did not store its file");

    cli::apply_legacy_bat_option(
        options, general,
        make_option(cli::LegacyOptionId::MBatWind, "--mBAT-wind", {"5"}));
    check(options.mbat_wind_ == 5000,
          "--mBAT-wind did not convert kilobases to bases");
}

void test_ld_valid(const std::filesystem::path& directory) {
    cli::LegacyLdOptions options;
    cli::LegacyGeneralOptions general;

    const std::filesystem::path first = directory / "ld.txt";
    std::ofstream(first) << "SNP A1 A2\n";
    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::Ld, "--ld", {first.string()}));
    check(options.ld_ && options.ld_file_ == first.string(),
          "--ld did not store its file");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdStep, "--ld-step", {"5"}));
    check(options.ld_search_ && options.ld_step_ == 5,
          "--ld-step did not store its value");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdWind, "--ld-wind", {"100"}));
    check(options.ld_wind_ == 100000,
          "--ld-wind did not convert kilobases to bases");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdPruningWind, "--ld-pruning-wind",
                    {"2000"}));
    check(options.ld_wind_ == 2000000,
          "--ld-pruning-wind did not convert kilobases to bases");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::MakeGrmWtWind, "--make-grm-wt-wind",
                    {"3000"}));
    check(options.ld_wind_ == 3000000,
          "--make-grm-wt-wind did not convert kilobases to bases");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdSig, "--ld-sig", {"0.05"}));
    check(options.ld_sig_ == 0.05, "--ld-sig did not store its value");

    cli::apply_legacy_ld_option(
        options, general, make_option(cli::LegacyOptionId::LdI, "--ld-i"));
    check(options.ld_i_, "--ld-i did not set its flag");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdPruning, "--ld-pruning", {"0.5"}));
    check(options.ld_prune_rsq_ == 0.5 && general.thread_flag_,
          "--ld-pruning did not store its value");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdScore, "--ld-score"));
    check(options.ld_score_flag_ && general.thread_flag_,
          "--ld-score did not set its flag");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdScoreAdj, "--ld-score-adj"));
    check(options.ldscore_adj_flag_, "--ld-score-adj did not set its flag");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdScoreMulti, "--ld-score-multi",
                    {first.string()}));
    check(options.ld_score_flag_ && options.ld_score_multi_file_ == first.string(),
          "--ld-score-multi did not store its file");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdRsqCutoff, "--ld-rsq-cutoff",
                    {"0.5"}));
    check(options.ld_rsq_cutoff_ == 0.5,
          "--ld-rsq-cutoff did not store its value");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdScoreRegion, "--ld-score-region"));
    check(options.ld_mean_rsq_seg_flag_ && options.ld_seg_ == 200000,
          "--ld-score-region without a value did not use the default size");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdScoreRegion, "--ld-score-region",
                    {"50"}));
    check(options.ld_seg_ == 50000,
          "--ld-score-region did not convert kilobases to bases");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdMaxRsq, "--ld-max-rsq"));
    check(options.ld_max_rsq_flag_ && general.thread_flag_,
          "--ld-max-rsq did not set its flag");

    cli::apply_legacy_ld_option(
        options, general,
        make_option(cli::LegacyOptionId::LdFile, "--ld-file", {"ld.bin"}));
    check(options.ld_file_ == "ld.bin", "--ld-file did not store its file");
}

void test_reml_and_data_minimal() {
    cli::LegacyRemlOptions reml;
    cli::LegacyGrmOptions grm;
    cli::LegacyGeneralOptions general;
    grm.m_grm_flag_ = true;
    cli::apply_legacy_reml_option(
        reml, grm, general,
        make_option(cli::LegacyOptionId::Reml, "--reml"));
    check(reml.reml_flag_ && general.thread_flag_ && reml.no_lrt_,
          "--reml did not disable the LRT for a multi-GRM input");
}

#ifndef _WIN32

void test_simulation_fatal() {
    bool ok = true;
    ok = expect_fatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::apply_legacy_simulation_option(
                     options, make_option(cli::LegacyOptionId::SimuCc,
                                          "--simu-cc", {"9", "20"}));
             },
             "Error: --simu-cc, Invalid number of cases. Minimum number 10.",
             "simu cases") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::apply_legacy_simulation_option(
                     options, make_option(cli::LegacyOptionId::SimuCc,
                                          "--simu-cc", {"20", "9"}));
             },
             "Error: --simu-cc, Invalid number of controls. Minimum number 10.",
             "simu controls") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::apply_legacy_simulation_option(
                     options, make_option(cli::LegacyOptionId::SimuRep,
                                          "--simu-rep", {"0"}));
             },
             "Error: --simu-rep should be within the range from 1 to 10000.",
             "simu reps low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::apply_legacy_simulation_option(
                     options, make_option(cli::LegacyOptionId::SimuRep,
                                          "--simu-rep", {"10001"}));
             },
             "Error: --simu-rep should be within the range from 1 to 10000.",
             "simu reps high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::apply_legacy_simulation_option(
                     options, make_option(cli::LegacyOptionId::SimuHsq,
                                          "--simu-hsq", {"1.5"}));
             },
             "Error: --simu-h2 should be within the range from 0 to 1.",
             "simu h2 high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::apply_legacy_simulation_option(
                     options, make_option(cli::LegacyOptionId::SimuHsq,
                                          "--simu-hsq", {"-0.1"}));
             },
             "Error: --simu-h2 should be within the range from 0 to 1.",
             "simu h2 low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::apply_legacy_simulation_option(
                     options, make_option(cli::LegacyOptionId::SimuK,
                                          "--simu-k", {"0.6"}));
             },
             "Error: --simu-K should be within the range from 0.0001 to 0.5.",
             "simu k high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::apply_legacy_simulation_option(
                     options, make_option(cli::LegacyOptionId::SimuK,
                                          "--simu-k", {"0.0"}));
             },
             "Error: --simu-K should be within the range from 0.0001 to 0.5.",
             "simu k low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::apply_legacy_simulation_option(
                     options, make_option(cli::LegacyOptionId::SimuSeed,
                                          "--simu-seed", {"100"}));
             },
             "Error: --simu-seed should be >100.", "simu seed") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::apply_legacy_simulation_option(
                     options, make_option(cli::LegacyOptionId::SimuEffMod,
                                          "--simu-eff-mod", {"2"}));
             },
             "Error: --simu-eff-mod should be 0 or 1.", "simu effect model") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::apply_legacy_simulation_option(
                     options,
                     make_option(cli::LegacyOptionId::SimuCausalLoci,
                                 "--simu-causal-loci",
                                 {"missing-causal-file.txt"}));
             },
             "cannot open the file [missing-causal-file.txt] to read.",
             "simu causal missing") &&
         ok;
    check(ok, "one or more simulation diagnostics differ");
    expect_invalid_argument(
        [] {
            cli::LegacySimulationOptions options;
            cli::apply_legacy_simulation_option(
                options, make_option(cli::LegacyOptionId::ThreadNum,
                                     "--thread-num", {"1"}));
        },
        "unexpected legacy option id 0", "simulation default branch");
}

void test_general_fatal() {
    bool ok = true;
    ok = expect_fatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::apply_legacy_general_option(
                     options, make_option(cli::LegacyOptionId::ThreadNum,
                                          "--thread-num", {"0"}));
             },
             "Error: \n  --thread-num should be from 1 to 1000.\n",
             "thread-num low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::apply_legacy_general_option(
                     options, make_option(cli::LegacyOptionId::ThreadNum,
                                          "--thread-num", {"1001"}));
             },
             "Error: \n  --thread-num should be from 1 to 1000.\n",
             "thread-num high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::apply_legacy_general_option(
                     options, make_option(cli::LegacyOptionId::Threads,
                                          "--threads", {"0"}));
             },
             "Error: \n  --threads should be from 1 to 1000.\n",
             "threads low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::apply_legacy_general_option(
                     options, make_option(cli::LegacyOptionId::Threads,
                                          "--threads", {"1001"}));
             },
             "Error: \n  --threads should be from 1 to 1000.\n",
             "threads high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::apply_legacy_general_option(
                     options, make_option(cli::LegacyOptionId::GenCall,
                                          "--gencall", {"-0.1"}));
             },
             "Error: \n  --gencall should be within the range from 0 to 1.\n",
             "gencall low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::apply_legacy_general_option(
                     options, make_option(cli::LegacyOptionId::GenCall,
                                          "--gencall", {"1.1"}));
             },
             "Error: \n  --gencall should be within the range from 0 to 1.\n",
             "gencall high") &&
         ok;
    check(ok, "one or more general option diagnostics differ");
    expect_invalid_argument(
        [] {
            cli::LegacyGeneralOptions options;
            cli::apply_legacy_general_option(
                options, make_option(cli::LegacyOptionId::Bfile, "--bfile",
                                     {"data"}));
        },
        "unexpected legacy option id 5", "general default branch");
}

void test_cojo_fatal() {
    bool ok = true;
    ok = expect_fatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::apply_legacy_cojo_option(
                     options, make_option(cli::LegacyOptionId::CojoTopSnps,
                                          "--cojo-top-SNPs", {"0"}));
             },
             "Error: \n --cojo-top-SNPs should be within the range from 1 to 10000.\n",
             "cojo top SNPs low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::apply_legacy_cojo_option(
                     options, make_option(cli::LegacyOptionId::CojoTopSnps,
                                          "--cojo-top-SNPs", {"10001"}));
             },
             "Error: \n --cojo-top-SNPs should be within the range from 1 to 10000.\n",
             "cojo top SNPs high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::apply_legacy_cojo_option(
                     options,
                     make_option(cli::LegacyOptionId::CojoP, "--cojo-p", {"0"}));
             },
             "Error: \n --cojo-p should be within the range from 0 to 0.05.\n",
             "cojo p low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::apply_legacy_cojo_option(
                     options, make_option(cli::LegacyOptionId::CojoP, "--cojo-p",
                                          {"0.06"}));
             },
             "Error: \n --cojo-p should be within the range from 0 to 0.05.\n",
             "cojo p high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::apply_legacy_cojo_option(
                     options, make_option(cli::LegacyOptionId::CojoCollinear,
                                          "--cojo-collinear", {"0.001"}));
             },
             "Error: \n --cojo-collinear should be within the ragne from 0.01 to 0.99.\n",
             "cojo collinear low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::apply_legacy_cojo_option(
                     options, make_option(cli::LegacyOptionId::CojoCollinear,
                                          "--cojo-collinear", {"0.995"}));
             },
             "Error: \n --cojo-collinear should be within the ragne from 0.01 to 0.99.\n",
             "cojo collinear high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::apply_legacy_cojo_option(
                     options, make_option(cli::LegacyOptionId::CojoWind,
                                          "--cojo-wind", {"100001"}));
             },
             "Error: \n invalid value for --cojo-wind. Valid range: 100 ~ 100000\n",
             "cojo wind high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::apply_legacy_cojo_option(
                     options,
                     make_option(cli::LegacyOptionId::CojoGc, "--cojo-gc", {"0.5"}));
             },
             "Error: \n invalid value specified after --cojo-gc.\n",
             "cojo gc low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::apply_legacy_cojo_option(
                     options,
                     make_option(cli::LegacyOptionId::CojoGc, "--cojo-gc", {"11"}));
             },
             "Error: \n invalid value specified after --cojo-gc.\n",
             "cojo gc high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::apply_legacy_cojo_option(
                     options, make_option(cli::LegacyOptionId::CojoSblup,
                                          "--cojo-sblup", {"-1"}));
             },
             "Error: \n invalid value for --cojo-sblup.\n", "cojo sblup") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::apply_legacy_cojo_option(
                     options, make_option(cli::LegacyOptionId::CojoFile,
                                          "--cojo-file",
                                          {"missing-summary-file.txt"}));
             },
             "cannot open the file [missing-summary-file.txt] to read.",
             "cojo file missing") &&
         ok;
    check(ok, "one or more cojo option diagnostics differ");
    expect_invalid_argument(
        [] {
            cli::LegacyCojoOptions options;
            cli::apply_legacy_cojo_option(
                options, make_option(cli::LegacyOptionId::ThreadNum,
                                     "--thread-num", {"1"}));
        },
        "unexpected legacy option id 0", "cojo default branch");
}

void test_bat_fatal() {
    bool ok = true;
    ok = expect_fatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_bat_option(
                     options, general,
                     make_option(cli::LegacyOptionId::FastBatLdCutoff,
                                 "--fastBAT-ld-cutoff", {"0.01"}));
             },
             "Error: \n --fastBAT_ld_cutoff should be > 0.1\n",
             "fastBAT ld cutoff") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_bat_option(
                     options, general,
                     make_option(cli::LegacyOptionId::FastBatWind,
                                 "--fastBAT-wind", {"-1"}));
             },
             "Error: \n invalid value for --fastBAT-wind. Valid range: 0 ~ 1000\n",
             "fastBAT wind low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_bat_option(
                     options, general,
                     make_option(cli::LegacyOptionId::FastBatWind,
                                 "--fastBAT-wind", {"1001"}));
             },
             "Error: \n invalid value for --fastBAT-wind. Valid range: 0 ~ 1000\n",
             "fastBAT wind high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_bat_option(
                     options, general,
                     make_option(cli::LegacyOptionId::FastBatSeg, "--fastBAT-seg",
                                 {"9"}));
             },
             "Error: \n invalid value for --fastBAT-seg. Valid range: 10 ~ 10000\n",
             "fastBAT seg low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_bat_option(
                     options, general,
                     make_option(cli::LegacyOptionId::FastBatSeg, "--fastBAT-seg",
                                 {"10001"}));
             },
             "Error: \n invalid value for --fastBAT-seg. Valid range: 10 ~ 10000\n",
             "fastBAT seg high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_bat_option(
                     options, general,
                     make_option(cli::LegacyOptionId::MBatSvdGamma,
                                 "--mBAT-svd-gamma", {"0.8"}));
             },
             "Error: \n --mBAT-svd-gamma recommend to be 0.9\n",
             "mBAT svd gamma") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_bat_option(
                     options, general,
                     make_option(cli::LegacyOptionId::MBatWind, "--mBAT-wind",
                                 {"1001"}));
             },
             "Error: \n invalid value for --mBAT-wind. Valid range: 0 ~ 1000\n",
             "mBAT wind high") &&
         ok;
    check(ok, "one or more BAT option diagnostics differ");
    expect_invalid_argument(
        [] {
            cli::LegacyBatOptions options;
            cli::LegacyGeneralOptions general;
            cli::apply_legacy_bat_option(
                options, general,
                make_option(cli::LegacyOptionId::ThreadNum, "--thread-num",
                            {"1"}));
        },
        "unexpected legacy option id 0", "bat default branch");
}

void test_ld_fatal() {
    bool ok = true;
    ok = expect_fatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_ld_option(
                     options, general,
                     make_option(cli::LegacyOptionId::LdStep, "--ld-step",
                                 {"0"}));
             },
             "Error: \n --ld-step should be within the range from 1 to 20.\n",
             "ld step low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_ld_option(
                     options, general,
                     make_option(cli::LegacyOptionId::LdStep, "--ld-step",
                                 {"21"}));
             },
             "Error: \n --ld-step should be within the range from 1 to 20.\n",
             "ld step high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_ld_option(
                     options, general,
                     make_option(cli::LegacyOptionId::LdWind, "--ld-wind",
                                 {"0.5"}));
             },
             "Error: \n  --ld-wind should be 1Kb or 20Mb.\n", "ld wind low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_ld_option(
                     options, general,
                     make_option(cli::LegacyOptionId::LdWind, "--ld-wind",
                                 {"30000"}));
             },
             "Error: \n  --ld-wind should be 1Kb or 20Mb.\n", "ld wind high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_ld_option(
                     options, general,
                     make_option(cli::LegacyOptionId::LdSig, "--ld-sig", {"0"}));
             },
             "Error: \n --ld-sig should be > 0.\n", "ld sig") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_ld_option(
                     options, general,
                     make_option(cli::LegacyOptionId::LdPruning, "--ld-pruning",
                                 {"0.00001"}));
             },
             "Error: \n --ld-pruning should be within the range from 0.0001 to 0.9999.\n",
             "ld pruning low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_ld_option(
                     options, general,
                     make_option(cli::LegacyOptionId::LdPruning, "--ld-pruning",
                                 {"1"}));
             },
             "Error: \n --ld-pruning should be within the range from 0.0001 to 0.9999.\n",
             "ld pruning high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_ld_option(
                     options, general,
                     make_option(cli::LegacyOptionId::LdRsqCutoff,
                                 "--ld-rsq-cutoff", {"-0.1"}));
             },
             "Error: \n  --ld-rsq-cutoff should be within the range from 0 to 1.\n",
             "ld rsq cutoff low") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_ld_option(
                     options, general,
                     make_option(cli::LegacyOptionId::LdRsqCutoff,
                                 "--ld-rsq-cutoff", {"1.1"}));
             },
             "Error: \n  --ld-rsq-cutoff should be within the range from 0 to 1.\n",
             "ld rsq cutoff high") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_ld_option(
                     options, general,
                     make_option(cli::LegacyOptionId::LdScoreRegion,
                                 "--ld-score-region", {"5"}));
             },
             "Error: \n the input value for --ld-score-region needs to be > 10.\n",
             "ld score region low") &&
         ok;
    check(ok, "one or more LD option diagnostics differ");
    expect_invalid_argument(
        [] {
            cli::LegacyLdOptions options;
            cli::LegacyGeneralOptions general;
            cli::apply_legacy_ld_option(
                options, general,
                make_option(cli::LegacyOptionId::ThreadNum, "--thread-num",
                            {"1"}));
        },
        "unexpected legacy option id 0", "ld default branch");
}

void test_data_fatal() {
    expect_fatal(
        [] {
            cli::LegacyDataOptions options;
            cli::LegacyGeneralOptions general;
            cli::apply_legacy_data_option(
                options, general,
                make_option(cli::LegacyOptionId::ImputRsq, "--imput-rsq",
                            {"1.5"}));
        },
        "Error: \n  --imput-rsq should be within the range from 0 to 1.\n",
        "imput rsq high");
}

void test_reml_fatal() {
    bool ok = true;
    ok = expect_fatal(
             [] {
                 cli::LegacyRemlOptions options;
                 cli::LegacyGrmOptions grm;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_reml_option(
                     options, grm, general,
                     make_option(cli::LegacyOptionId::HeRegBivar,
                                 "--HEreg-bivar", {"1"}));
             },
             "Error: \n --HEreg-bivar. Please specify two traits for the bivariate HE regression analysis.",
             "hereg bivar one trait") &&
         ok;
    ok = expect_fatal(
             [] {
                 cli::LegacyRemlOptions options;
                 cli::LegacyGrmOptions grm;
                 cli::LegacyGeneralOptions general;
                 cli::apply_legacy_reml_option(
                     options, grm, general,
                     make_option(cli::LegacyOptionId::HeRegBivar,
                                 "--HEreg-bivar", {"1", "1"}));
             },
             "Error: \n --HEreg-bivar. Invalid input parameters.",
             "hereg bivar equal traits") &&
         ok;
    check(ok, "one or more REML option diagnostics differ");
}

#endif

} // namespace

int main() {
    TempDirectory temporary;
    if (!temporary.valid()) {
        std::cerr << "could not create a temporary test directory" << std::endl;
        return 2;
    }

    test_simulation_valid(temporary.path());
    test_general_valid();
    test_cojo_valid(temporary.path());
    test_bat_valid(temporary.path());
    test_ld_valid(temporary.path());
    test_reml_and_data_minimal();
#ifndef _WIN32
    test_simulation_fatal();
    test_general_fatal();
    test_cojo_fatal();
    test_bat_fatal();
    test_ld_fatal();
    test_data_fatal();
    test_reml_fatal();
#endif

    if (failures != 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all legacy option apply checks passed" << std::endl;
    return 0;
}
