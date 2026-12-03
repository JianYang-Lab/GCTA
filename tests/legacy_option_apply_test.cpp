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
std::string captureOutput(Callback callback) {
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

cli::ParsedOption makeOption(cli::LegacyOptionId id, const char* flag,
                             std::vector<std::string> values = {}) {
    return {static_cast<cli::OptionId>(id), flag, std::move(values), 1};
}

std::string stripAnsi(std::string text) {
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

void expectInvalidArgument(const std::function<void()>& action,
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

bool expectFatal(const std::function<void()>& action,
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
    const std::string stripped = stripAnsi(contents);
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

void testSimulationValid(const std::filesystem::path& directory) {
    cli::LegacySimulationOptions options;
    check(std::isfinite(options.simuSeed),
          "simulation constructor did not initialize the seed");

    cli::applyLegacySimulationOption(
        options, makeOption(cli::LegacyOptionId::SimuQt, "--simu-qt"));
    check(options.simuQtFlag, "--simu-qt did not set its flag");

    std::string output = captureOutput([&] {
        cli::applyLegacySimulationOption(
            options, makeOption(cli::LegacyOptionId::SimuCc, "--simu-cc",
                                {"12", "34"}));
    });
    check(options.simuCc && options.simuCaseNum == 12 &&
              options.simuControlNum == 34,
          "--simu-cc did not store the case and control counts");
    check(output == "--simu-cc 12 34\n", "--simu-cc printed \"" + output + "\"");

    cli::applyLegacySimulationOption(
        options, makeOption(cli::LegacyOptionId::SimuRep, "--simu-rep", {"5"}));
    check(options.simuRep == 5, "--simu-rep did not store its value");

    cli::applyLegacySimulationOption(
        options, makeOption(cli::LegacyOptionId::SimuHsq, "--simu-hsq", {"0.5"}));
    check(options.simuH2 == 0.5, "--simu-hsq did not store its value");

    cli::applyLegacySimulationOption(
        options, makeOption(cli::LegacyOptionId::SimuK, "--simu-k", {"0.01"}));
    check(options.simuK == 0.01, "--simu-k did not store its value");

    const std::filesystem::path causal_path = directory / "causal.txt";
    std::ofstream(causal_path) << "rs1 0.1\n";
    cli::applyLegacySimulationOption(
        options, makeOption(cli::LegacyOptionId::SimuCausalLoci,
                            "--simu-causal-loci",
                            {causal_path.string()}));
    check(options.simuCausal == causal_path.string(),
          "--simu-causal-loci did not store its file");

    cli::applyLegacySimulationOption(options,
                                     makeOption(cli::LegacyOptionId::SimuEmbayesb,
                                                "--simu-embayesb"));
    check(options.simuEmbFlag, "--simu-embayesb did not set its flag");

    cli::applyLegacySimulationOption(
        options, makeOption(cli::LegacyOptionId::SimuOuputCausal,
                            "--simu-output-causal"));
    check(options.simuOutputCausal,
          "--simu-output-causal did not set its flag");

    cli::applyLegacySimulationOption(
        options,
        makeOption(cli::LegacyOptionId::SimuSeed, "--simu-seed", {"101.5"}));
    check(options.simuSeed == 101.5, "--simu-seed did not store its value");

    cli::applyLegacySimulationOption(
        options,
        makeOption(cli::LegacyOptionId::SimuEffMod, "--simu-eff-mod", {"1"}));
    check(options.simuEffMod == 1, "--simu-eff-mod did not store its value");

    const std::filesystem::path hapmap_path = directory / "hapmap.txt";
    cli::applyLegacySimulationOption(
        options, makeOption(cli::LegacyOptionId::HapmapGenetDst,
                            "--hapmap-genet-dst", {hapmap_path.string()}));
    check(options.hapmapGenetDst &&
              options.hapmapGenetDstFile == hapmap_path.string(),
          "--hapmap-genet-dst did not store its file");
}

void testGeneralValid() {
    cli::LegacyGeneralOptions options;
    check(options.threadNum > 0,
          "general constructor did not read the OpenMP thread count");

    std::string output = captureOutput([&] {
        cli::applyLegacyGeneralOption(
            options,
            makeOption(cli::LegacyOptionId::ThreadNum, "--thread-num", {"4"}));
    });
    check(options.threadNum == 4, "--thread-num did not store its value");
    check(output == "--thread-num 4\n", "--thread-num printed \"" + output + "\"");

    output = captureOutput([&] {
        cli::applyLegacyGeneralOption(
            options,
            makeOption(cli::LegacyOptionId::Threads, "--threads", {"7"}));
    });
    check(options.threadNum == 7, "--threads did not store its value");
    check(output == "--threads 7\n", "--threads printed \"" + output + "\"");

    cli::applyLegacyGeneralOption(
        options, makeOption(cli::LegacyOptionId::RawFiles, "--raw-files",
                            {"raw.txt"}));
    check(options.rawFilenameFile == "raw.txt",
          "--raw-files did not store its file");

    cli::applyLegacyGeneralOption(
        options, makeOption(cli::LegacyOptionId::RawSummary, "--raw-summary",
                            {"summary.txt"}));
    check(options.rawSummaryFile == "summary.txt",
          "--raw-summary did not store its file");

    cli::applyLegacyGeneralOption(
        options, makeOption(cli::LegacyOptionId::GenCall, "--gencall", {"0.5"}));
    check(options.gcCutoff == 0.5, "--gencall did not store its value");
}

void testCojoValid(const std::filesystem::path& directory) {
    cli::LegacyCojoOptions options;

    const std::filesystem::path summary_path = directory / "summary.txt";
    std::ofstream(summary_path) << "SNP A1 A2 freq b se p N\n";
    cli::applyLegacyCojoOption(
        options, makeOption(cli::LegacyOptionId::CojoFile, "--cojo-file",
                            {summary_path.string()}));
    check(options.massocFile == summary_path.string(),
          "--cojo-file did not store its file");

    cli::applyLegacyCojoOption(
        options, makeOption(cli::LegacyOptionId::CojoSlct, "--cojo-slct"));
    check(options.massocSlctFlag && options.massocMldSlctAlg == 0,
          "--cojo-slct did not select the stepwise algorithm");

    options = cli::LegacyCojoOptions{};
    cli::applyLegacyCojoOption(options, makeOption(cli::LegacyOptionId::CojoStepwise,
                                                   "--cojo-stepwise"));
    check(options.massocSlctFlag && options.massocMldSlctAlg == 0,
          "--cojo-stepwise did not select the stepwise algorithm");

    cli::applyLegacyCojoOption(options, makeOption(cli::LegacyOptionId::CojoForward,
                                                   "--cojo-forward"));
    check(options.massocSlctFlag && options.massocMldSlctAlg == 1,
          "--cojo-forward did not select the forward algorithm");

    cli::applyLegacyCojoOption(options, makeOption(cli::LegacyOptionId::CojoBackward,
                                                   "--cojo-backward"));
    check(options.massocSlctFlag && options.massocMldSlctAlg == 2,
          "--cojo-backward did not select the backward algorithm");

    cli::applyLegacyCojoOption(
        options, makeOption(cli::LegacyOptionId::CojoTopSNPs, "--cojo-top-SNPs",
                            {"5"}));
    check(options.massocTopSNPs == 5,
          "--cojo-top-SNPs did not store its value");

    cli::applyLegacyCojoOption(options, makeOption(cli::LegacyOptionId::CojoActualGeno,
                                                   "--cojo-actual-geno"));
    check(!options.massocActualGenoFlag,
          "--cojo-actual-geno did not disable its flag");

    cli::applyLegacyCojoOption(
        options, makeOption(cli::LegacyOptionId::CojoP, "--cojo-p", {"0.01"}));
    check(options.massocP == 0.01, "--cojo-p did not store its value");

    cli::applyLegacyCojoOption(
        options, makeOption(cli::LegacyOptionId::RestrictOutputPC,
                            "--cojo-restrict-pc", {"0.05"}));
    check(options.massocOutPThresh == 0.05,
          "--cojo-restrict-pc did not store its value");

    cli::applyLegacyCojoOption(
        options, makeOption(cli::LegacyOptionId::CojoCollinear,
                            "--cojo-collinear", {"0.5"}));
    check(options.massocCollinear == 0.5,
          "--cojo-collinear did not store its value");

    cli::applyLegacyCojoOption(
        options,
        makeOption(cli::LegacyOptionId::CojoWind, "--cojo-wind", {"100"}));
    check(options.massocWind == 100000,
          "--cojo-wind did not convert kilobases to bases");

    cli::applyLegacyCojoOption(
        options, makeOption(cli::LegacyOptionId::CojoJoint, "--cojo-joint"));
    check(options.massocJointFlag, "--cojo-joint did not set its flag");

    cli::applyLegacyCojoOption(
        options,
        makeOption(cli::LegacyOptionId::CojoCond, "--cojo-cond", {"cond.txt"}));
    check(options.massocCondSnplist == "cond.txt",
          "--cojo-cond did not store its file");

    cli::applyLegacyCojoOption(
        options, makeOption(cli::LegacyOptionId::CojoGc, "--cojo-gc"));
    check(options.massocGcFlag && options.massocGcVal == -1,
          "--cojo-gc without a value did not use the default value");

    cli::applyLegacyCojoOption(
        options, makeOption(cli::LegacyOptionId::CojoGc, "--cojo-gc", {"2"}));
    check(options.massocGcVal == 2, "--cojo-gc did not store its value");

    cli::applyLegacyCojoOption(
        options,
        makeOption(cli::LegacyOptionId::CojoSblup, "--cojo-sblup", {"150"}));
    check(options.massocSblupFlag && options.massocSblupFac == 150,
          "--cojo-sblup did not store its value");
}

void testBatValid(const std::filesystem::path& directory) {
    cli::LegacyBatOptions options;
    cli::LegacyGeneralOptions general;

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::FastBatWriteSnpset,
                   "--fastBAT-write-snpset"));
    check(options.sbatWriteSnpset,
          "--fastBAT-write-snpset did not set its flag");

    const std::filesystem::path first = directory / "bat.txt";
    std::ofstream(first) << "SNP b se p\n";
    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::FastBat, "--fastBAT",
                   {first.string()}));
    check(options.sbatSAssocFile == first.string(),
          "--fastBAT did not store its file");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::FastBatGeneList, "--fastBAT-gene-list",
                   {first.string()}));
    check(options.sbatGAnnoFile == first.string(),
          "--fastBAT-gene-list did not store its file");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::FastBatSetList, "--fastBAT-set-list",
                   {first.string()}));
    check(options.sbatSnpsetFile == first.string(),
          "--fastBAT-set-list did not store its file");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::FastBatWind, "--fastBAT-wind", {"10"}));
    check(options.sbatWind == 10000,
          "--fastBAT-wind did not convert kilobases to bases");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::FastBatSeg, "--fastBAT-seg"));
    check(options.sbatSegFlag && general.threadFlag &&
              options.sbatSegSize == 100000,
          "--fastBAT-seg without a value did not use the default size");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::FastBatSeg, "--fastBAT-seg", {"50"}));
    check(options.sbatSegSize == 50000,
          "--fastBAT-seg did not convert kilobases to bases");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::MBatSvdGamma, "--mBAT-svd-gamma",
                   {"0.9"}));
    check(options.mbatSvdGamma == 0.9,
          "--mBAT-svd-gamma did not store its value");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::MBatWriteSnpset,
                   "--mBAT-write-snpset"));
    check(options.mbatWriteSnpset,
          "--mBAT-write-snpset did not set its flag");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::MBatPrintAllP, "--mBAT-print-all-p"));
    check(options.mbatPrintAllP,
          "--mBAT-print-all-p did not set its flag");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::MBatCombo, "--mBAT-combo",
                   {first.string()}));
    check(options.mbatSAssocFile == first.string(),
          "--mBAT-combo did not store its file");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::MBatGeneList, "--mBAT-gene-list",
                   {first.string()}));
    check(options.mbatGAnnoFile == first.string(),
          "--mBAT-gene-list did not store its file");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::MBatSetList, "--mBAT-set-list",
                   {first.string()}));
    check(options.mbatSnpsetFile == first.string(),
          "--mBAT-set-list did not store its file");

    cli::applyLegacyBatOption(
        options, general,
        makeOption(cli::LegacyOptionId::MBatWind, "--mBAT-wind", {"5"}));
    check(options.mbatWind == 5000,
          "--mBAT-wind did not convert kilobases to bases");
}

void testLdValid(const std::filesystem::path& directory) {
    cli::LegacyLdOptions options;
    cli::LegacyGeneralOptions general;

    const std::filesystem::path first = directory / "ld.txt";
    std::ofstream(first) << "SNP A1 A2\n";
    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::Ld, "--ld", {first.string()}));
    check(options.ld && options.ldFile == first.string(),
          "--ld did not store its file");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdStep, "--ld-step", {"5"}));
    check(options.ldSearch && options.ldStep == 5,
          "--ld-step did not store its value");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdWind, "--ld-wind", {"100"}));
    check(options.ldWind == 100000,
          "--ld-wind did not convert kilobases to bases");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdPruningWind, "--ld-pruning-wind",
                   {"2000"}));
    check(options.ldWind == 2000000,
          "--ld-pruning-wind did not convert kilobases to bases");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::MakeGrmWtWind, "--make-grm-wt-wind",
                   {"3000"}));
    check(options.ldWind == 3000000,
          "--make-grm-wt-wind did not convert kilobases to bases");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdSig, "--ld-sig", {"0.05"}));
    check(options.ldSig == 0.05, "--ld-sig did not store its value");

    cli::applyLegacyLdOption(
        options, general, makeOption(cli::LegacyOptionId::LdI, "--ld-i"));
    check(options.ldI, "--ld-i did not set its flag");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdPruning, "--ld-pruning", {"0.5"}));
    check(options.ldPruneRsq == 0.5 && general.threadFlag,
          "--ld-pruning did not store its value");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdScore, "--ld-score"));
    check(options.ldScoreFlag && general.threadFlag,
          "--ld-score did not set its flag");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdScoreAdj, "--ld-score-adj"));
    check(options.ldscoreAdjFlag, "--ld-score-adj did not set its flag");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdScoreMulti, "--ld-score-multi",
                   {first.string()}));
    check(options.ldScoreFlag && options.ldScoreMultiFile == first.string(),
          "--ld-score-multi did not store its file");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdRsqCutoff, "--ld-rsq-cutoff",
                   {"0.5"}));
    check(options.ldRsqCutoff == 0.5,
          "--ld-rsq-cutoff did not store its value");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdScoreRegion, "--ld-score-region"));
    check(options.ldMeanRsqSegFlag && options.ldSeg == 200000,
          "--ld-score-region without a value did not use the default size");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdScoreRegion, "--ld-score-region",
                   {"50"}));
    check(options.ldSeg == 50000,
          "--ld-score-region did not convert kilobases to bases");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdMaxRsq, "--ld-max-rsq"));
    check(options.ldMaxRsqFlag && general.threadFlag,
          "--ld-max-rsq did not set its flag");

    cli::applyLegacyLdOption(
        options, general,
        makeOption(cli::LegacyOptionId::LdFile, "--ld-file", {"ld.bin"}));
    check(options.ldFile == "ld.bin", "--ld-file did not store its file");
}

void testRemlAndDataMinimal() {
    cli::LegacyRemlOptions reml;
    cli::LegacyGrmOptions grm;
    cli::LegacyGeneralOptions general;
    grm.mGrmFlag = true;
    cli::applyLegacyRemlOption(
        reml, grm, general,
        makeOption(cli::LegacyOptionId::Reml, "--reml"));
    check(reml.remlFlag && general.threadFlag && reml.noLrt,
          "--reml did not disable the LRT for a multi-GRM input");
}

#ifndef _WIN32

void testSimulationFatal() {
    bool ok = true;
    ok = expectFatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::applyLegacySimulationOption(
                     options, makeOption(cli::LegacyOptionId::SimuCc,
                                         "--simu-cc", {"9", "20"}));
             },
             "Error: --simu-cc, Invalid number of cases. Minimum number 10.",
             "simu cases") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::applyLegacySimulationOption(
                     options, makeOption(cli::LegacyOptionId::SimuCc,
                                         "--simu-cc", {"20", "9"}));
             },
             "Error: --simu-cc, Invalid number of controls. Minimum number 10.",
             "simu controls") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::applyLegacySimulationOption(
                     options, makeOption(cli::LegacyOptionId::SimuRep,
                                         "--simu-rep", {"0"}));
             },
             "Error: --simu-rep should be within the range from 1 to 10000.",
             "simu reps low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::applyLegacySimulationOption(
                     options, makeOption(cli::LegacyOptionId::SimuRep,
                                         "--simu-rep", {"10001"}));
             },
             "Error: --simu-rep should be within the range from 1 to 10000.",
             "simu reps high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::applyLegacySimulationOption(
                     options, makeOption(cli::LegacyOptionId::SimuHsq,
                                         "--simu-hsq", {"1.5"}));
             },
             "Error: --simu-h2 should be within the range from 0 to 1.",
             "simu h2 high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::applyLegacySimulationOption(
                     options, makeOption(cli::LegacyOptionId::SimuHsq,
                                         "--simu-hsq", {"-0.1"}));
             },
             "Error: --simu-h2 should be within the range from 0 to 1.",
             "simu h2 low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::applyLegacySimulationOption(
                     options, makeOption(cli::LegacyOptionId::SimuK,
                                         "--simu-k", {"0.6"}));
             },
             "Error: --simu-K should be within the range from 0.0001 to 0.5.",
             "simu k high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::applyLegacySimulationOption(
                     options, makeOption(cli::LegacyOptionId::SimuK,
                                         "--simu-k", {"0.0"}));
             },
             "Error: --simu-K should be within the range from 0.0001 to 0.5.",
             "simu k low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::applyLegacySimulationOption(
                     options, makeOption(cli::LegacyOptionId::SimuSeed,
                                         "--simu-seed", {"100"}));
             },
             "Error: --simu-seed should be >100.", "simu seed") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::applyLegacySimulationOption(
                     options, makeOption(cli::LegacyOptionId::SimuEffMod,
                                         "--simu-eff-mod", {"2"}));
             },
             "Error: --simu-eff-mod should be 0 or 1.", "simu effect model") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacySimulationOptions options;
                 cli::applyLegacySimulationOption(
                     options,
                     makeOption(cli::LegacyOptionId::SimuCausalLoci,
                                "--simu-causal-loci",
                                {"missing-causal-file.txt"}));
             },
             "cannot open the file [missing-causal-file.txt] to read.",
             "simu causal missing") &&
         ok;
    check(ok, "one or more simulation diagnostics differ");
    expectInvalidArgument(
        [] {
            cli::LegacySimulationOptions options;
            cli::applyLegacySimulationOption(
                options, makeOption(cli::LegacyOptionId::ThreadNum,
                                    "--thread-num", {"1"}));
        },
        "unexpected legacy option id 0", "simulation default branch");
}

void testGeneralFatal() {
    bool ok = true;
    ok = expectFatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::applyLegacyGeneralOption(
                     options, makeOption(cli::LegacyOptionId::ThreadNum,
                                         "--thread-num", {"0"}));
             },
             "Error: \n  --thread-num should be from 1 to 1000.\n",
             "thread-num low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::applyLegacyGeneralOption(
                     options, makeOption(cli::LegacyOptionId::ThreadNum,
                                         "--thread-num", {"1001"}));
             },
             "Error: \n  --thread-num should be from 1 to 1000.\n",
             "thread-num high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::applyLegacyGeneralOption(
                     options, makeOption(cli::LegacyOptionId::Threads,
                                         "--threads", {"0"}));
             },
             "Error: \n  --threads should be from 1 to 1000.\n",
             "threads low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::applyLegacyGeneralOption(
                     options, makeOption(cli::LegacyOptionId::Threads,
                                         "--threads", {"1001"}));
             },
             "Error: \n  --threads should be from 1 to 1000.\n",
             "threads high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::applyLegacyGeneralOption(
                     options, makeOption(cli::LegacyOptionId::GenCall,
                                         "--gencall", {"-0.1"}));
             },
             "Error: \n  --gencall should be within the range from 0 to 1.\n",
             "gencall low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyGeneralOptions options;
                 cli::applyLegacyGeneralOption(
                     options, makeOption(cli::LegacyOptionId::GenCall,
                                         "--gencall", {"1.1"}));
             },
             "Error: \n  --gencall should be within the range from 0 to 1.\n",
             "gencall high") &&
         ok;
    check(ok, "one or more general option diagnostics differ");
    expectInvalidArgument(
        [] {
            cli::LegacyGeneralOptions options;
            cli::applyLegacyGeneralOption(
                options, makeOption(cli::LegacyOptionId::Bfile, "--bfile",
                                    {"data"}));
        },
        "unexpected legacy option id 5", "general default branch");
}

void testCojoFatal() {
    bool ok = true;
    ok = expectFatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::applyLegacyCojoOption(
                     options, makeOption(cli::LegacyOptionId::CojoTopSNPs,
                                         "--cojo-top-SNPs", {"0"}));
             },
             "Error: \n --cojo-top-SNPs should be within the range from 1 to 10000.\n",
             "cojo top SNPs low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::applyLegacyCojoOption(
                     options, makeOption(cli::LegacyOptionId::CojoTopSNPs,
                                         "--cojo-top-SNPs", {"10001"}));
             },
             "Error: \n --cojo-top-SNPs should be within the range from 1 to 10000.\n",
             "cojo top SNPs high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::applyLegacyCojoOption(
                     options,
                     makeOption(cli::LegacyOptionId::CojoP, "--cojo-p", {"0"}));
             },
             "Error: \n --cojo-p should be within the range from 0 to 0.05.\n",
             "cojo p low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::applyLegacyCojoOption(
                     options, makeOption(cli::LegacyOptionId::CojoP, "--cojo-p",
                                         {"0.06"}));
             },
             "Error: \n --cojo-p should be within the range from 0 to 0.05.\n",
             "cojo p high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::applyLegacyCojoOption(
                     options, makeOption(cli::LegacyOptionId::CojoCollinear,
                                         "--cojo-collinear", {"0.001"}));
             },
             "Error: \n --cojo-collinear should be within the ragne from 0.01 to 0.99.\n",
             "cojo collinear low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::applyLegacyCojoOption(
                     options, makeOption(cli::LegacyOptionId::CojoCollinear,
                                         "--cojo-collinear", {"0.995"}));
             },
             "Error: \n --cojo-collinear should be within the ragne from 0.01 to 0.99.\n",
             "cojo collinear high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::applyLegacyCojoOption(
                     options, makeOption(cli::LegacyOptionId::CojoWind,
                                         "--cojo-wind", {"100001"}));
             },
             "Error: \n invalid value for --cojo-wind. Valid range: 100 ~ 100000\n",
             "cojo wind high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::applyLegacyCojoOption(
                     options,
                     makeOption(cli::LegacyOptionId::CojoGc, "--cojo-gc", {"0.5"}));
             },
             "Error: \n invalid value specified after --cojo-gc.\n",
             "cojo gc low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::applyLegacyCojoOption(
                     options,
                     makeOption(cli::LegacyOptionId::CojoGc, "--cojo-gc", {"11"}));
             },
             "Error: \n invalid value specified after --cojo-gc.\n",
             "cojo gc high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::applyLegacyCojoOption(
                     options, makeOption(cli::LegacyOptionId::CojoSblup,
                                         "--cojo-sblup", {"-1"}));
             },
             "Error: \n invalid value for --cojo-sblup.\n", "cojo sblup") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyCojoOptions options;
                 cli::applyLegacyCojoOption(
                     options, makeOption(cli::LegacyOptionId::CojoFile,
                                         "--cojo-file",
                                         {"missing-summary-file.txt"}));
             },
             "cannot open the file [missing-summary-file.txt] to read.",
             "cojo file missing") &&
         ok;
    check(ok, "one or more cojo option diagnostics differ");
    expectInvalidArgument(
        [] {
            cli::LegacyCojoOptions options;
            cli::applyLegacyCojoOption(
                options, makeOption(cli::LegacyOptionId::ThreadNum,
                                    "--thread-num", {"1"}));
        },
        "unexpected legacy option id 0", "cojo default branch");
}

void testBatFatal() {
    bool ok = true;
    ok = expectFatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyBatOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::FastBatLdCutoff,
                                "--fastBAT-ld-cutoff", {"0.01"}));
             },
             "Error: \n --fastBAT_ld_cutoff should be > 0.1\n",
             "fastBAT ld cutoff") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyBatOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::FastBatWind,
                                "--fastBAT-wind", {"-1"}));
             },
             "Error: \n invalid value for --fastBAT-wind. Valid range: 0 ~ 1000\n",
             "fastBAT wind low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyBatOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::FastBatWind,
                                "--fastBAT-wind", {"1001"}));
             },
             "Error: \n invalid value for --fastBAT-wind. Valid range: 0 ~ 1000\n",
             "fastBAT wind high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyBatOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::FastBatSeg, "--fastBAT-seg",
                                {"9"}));
             },
             "Error: \n invalid value for --fastBAT-seg. Valid range: 10 ~ 10000\n",
             "fastBAT seg low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyBatOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::FastBatSeg, "--fastBAT-seg",
                                {"10001"}));
             },
             "Error: \n invalid value for --fastBAT-seg. Valid range: 10 ~ 10000\n",
             "fastBAT seg high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyBatOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::MBatSvdGamma,
                                "--mBAT-svd-gamma", {"0.8"}));
             },
             "Error: \n --mBAT-svd-gamma recommend to be 0.9\n",
             "mBAT svd gamma") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyBatOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyBatOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::MBatWind, "--mBAT-wind",
                                {"1001"}));
             },
             "Error: \n invalid value for --mBAT-wind. Valid range: 0 ~ 1000\n",
             "mBAT wind high") &&
         ok;
    check(ok, "one or more BAT option diagnostics differ");
    expectInvalidArgument(
        [] {
            cli::LegacyBatOptions options;
            cli::LegacyGeneralOptions general;
            cli::applyLegacyBatOption(
                options, general,
                makeOption(cli::LegacyOptionId::ThreadNum, "--thread-num",
                           {"1"}));
        },
        "unexpected legacy option id 0", "bat default branch");
}

void testLdFatal() {
    bool ok = true;
    ok = expectFatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyLdOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::LdStep, "--ld-step",
                                {"0"}));
             },
             "Error: \n --ld-step should be within the range from 1 to 20.\n",
             "ld step low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyLdOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::LdStep, "--ld-step",
                                {"21"}));
             },
             "Error: \n --ld-step should be within the range from 1 to 20.\n",
             "ld step high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyLdOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::LdWind, "--ld-wind",
                                {"0.5"}));
             },
             "Error: \n  --ld-wind should be 1Kb or 20Mb.\n", "ld wind low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyLdOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::LdWind, "--ld-wind",
                                {"30000"}));
             },
             "Error: \n  --ld-wind should be 1Kb or 20Mb.\n", "ld wind high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyLdOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::LdSig, "--ld-sig", {"0"}));
             },
             "Error: \n --ld-sig should be > 0.\n", "ld sig") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyLdOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::LdPruning, "--ld-pruning",
                                {"0.00001"}));
             },
             "Error: \n --ld-pruning should be within the range from 0.0001 to 0.9999.\n",
             "ld pruning low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyLdOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::LdPruning, "--ld-pruning",
                                {"1"}));
             },
             "Error: \n --ld-pruning should be within the range from 0.0001 to 0.9999.\n",
             "ld pruning high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyLdOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::LdRsqCutoff,
                                "--ld-rsq-cutoff", {"-0.1"}));
             },
             "Error: \n  --ld-rsq-cutoff should be within the range from 0 to 1.\n",
             "ld rsq cutoff low") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyLdOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::LdRsqCutoff,
                                "--ld-rsq-cutoff", {"1.1"}));
             },
             "Error: \n  --ld-rsq-cutoff should be within the range from 0 to 1.\n",
             "ld rsq cutoff high") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyLdOptions options;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyLdOption(
                     options, general,
                     makeOption(cli::LegacyOptionId::LdScoreRegion,
                                "--ld-score-region", {"5"}));
             },
             "Error: \n the input value for --ld-score-region needs to be > 10.\n",
             "ld score region low") &&
         ok;
    check(ok, "one or more LD option diagnostics differ");
    expectInvalidArgument(
        [] {
            cli::LegacyLdOptions options;
            cli::LegacyGeneralOptions general;
            cli::applyLegacyLdOption(
                options, general,
                makeOption(cli::LegacyOptionId::ThreadNum, "--thread-num",
                           {"1"}));
        },
        "unexpected legacy option id 0", "ld default branch");
}

void testDataFatal() {
    expectFatal(
        [] {
            cli::LegacyDataOptions options;
            cli::LegacyGeneralOptions general;
            cli::applyLegacyDataOption(
                options, general,
                makeOption(cli::LegacyOptionId::ImputRsq, "--imput-rsq",
                           {"1.5"}));
        },
        "Error: \n  --imput-rsq should be within the range from 0 to 1.\n",
        "imput rsq high");
}

void testRemlFatal() {
    bool ok = true;
    ok = expectFatal(
             [] {
                 cli::LegacyRemlOptions options;
                 cli::LegacyGrmOptions grm;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyRemlOption(
                     options, grm, general,
                     makeOption(cli::LegacyOptionId::HeRegBivar,
                                "--HEreg-bivar", {"1"}));
             },
             "Error: \n --HEreg-bivar. Please specify two traits for the bivariate HE regression analysis.",
             "hereg bivar one trait") &&
         ok;
    ok = expectFatal(
             [] {
                 cli::LegacyRemlOptions options;
                 cli::LegacyGrmOptions grm;
                 cli::LegacyGeneralOptions general;
                 cli::applyLegacyRemlOption(
                     options, grm, general,
                     makeOption(cli::LegacyOptionId::HeRegBivar,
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

    testSimulationValid(temporary.path());
    testGeneralValid();
    testCojoValid(temporary.path());
    testBatValid(temporary.path());
    testLdValid(temporary.path());
    testRemlAndDataMinimal();
#ifndef _WIN32
    testSimulationFatal();
    testGeneralFatal();
    testCojoFatal();
    testBatFatal();
    testLdFatal();
    testDataFatal();
    testRemlFatal();
#endif

    if (failures != 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all legacy option apply checks passed" << std::endl;
    return 0;
}
