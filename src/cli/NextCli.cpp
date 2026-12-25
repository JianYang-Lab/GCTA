// Router of the typed top-level entry. It dispatches on the command word in
// argv[1] and never parses family options itself; each family router owns
// its own option parsing.

#include "cli/NextCli.h"

#include "cli/BatCli.h"
#include "cli/BlupSnpCli.h"
#include "cli/CojoCli.h"
#include "cli/DataCli.h"
#include "cli/EqtlCli.h"
#include "cli/FastGwaCli.h"
#include "cli/GrmCli.h"
#include "cli/HapmapDistanceCli.h"
#include "cli/HeCli.h"
#include "cli/LdCli.h"
#include "cli/LegacyTranslator.h"
#include "cli/MlmaCli.h"
#include "cli/MrCli.h"
#include "cli/PopulationCli.h"
#include "cli/RemlCli.h"
#include "cli/SimulationCli.h"

#include "infra/Logger.h"
#include "infra/system_info.h"
#include "infra/terminal.h"
#include "infra/version.h"

#include <fmt/format.h>

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

namespace cli {
namespace {

// One retired raw spelling and the typed command that replaces it. An empty
// replacement marks the flag-only rename handled by the shared thread hint.
struct RetiredFlagMapping {
    const char* spelling_;
    const char* replacement_;
};

// Common legacy spellings that would otherwise be reported only as an unknown
// command. The full flag table stays in the CLI ledgers; this compact map
// covers the spellings users most often carry over from the raw CLI.
constexpr RetiredFlagMapping RETIRED_FLAG_MAPPINGS[] = {
    {"--make-grm", "grm build"},
    {"--make-grm-d", "grm build"},
    {"--make-grm-xchr", "grm build"},
    {"--make-grm-inbred", "grm build"},
    {"make-grm", "grm build"},
    {"--reml", "reml univariate"},
    {"greml", "reml univariate"},
    {"--reml-bivar", "reml bivariate"},
    {"--HEreg", "he univariate"},
    {"--HEreg-bivar", "he bivariate"},
    {"--pca", "grm pca"},
    {"pca", "grm pca"},
    {"--mlma", "mlma model"},
    {"--mlma-loco", "mlma loco"},
    {"fastGWA", "fastgwa lr"},
    {"--fastGWA-lr", "fastgwa lr"},
    {"--fastGWA-mlm", "fastgwa mlm"},
    {"--fastGWA-mlm-exact", "fastgwa exact"},
    {"--fastGWA-mlm-binary", "fastgwa binary"},
    {"--cojo-slct", "cojo select"},
    {"--cojo-joint", "cojo joint"},
    {"--cojo-cond", "cojo cond"},
    {"--cojo-sblup", "cojo sblup"},
    {"--fastBAT", "fastbat gene"},
    {"fastBAT", "fastbat gene"},
    {"--mBAT-combo", "mbat gene"},
    {"mBAT", "mbat gene"},
    {"--acat", "acat"},
    {"--gsmr-direction", "gsmr"},
    {"--exposure", "gsmr"},
    {"--mtcojo-file", "mtcojo"},
    {"--make-bed", "data make-bed"},
    {"--freq", "data freq"},
    {"--ld-score", "ld score"},
    {"--ld-pruning", "ld prune"},
    {"--simu-qt", "simu qt"},
    {"--simu-cc", "simu cc"},
    {"--fst", "fst"},
    {"--ibc", "ibc"},
    {"--blup-snp", "blup-snp"},
    {"--make-erm", "erm"},
    {"--ecojo", "ecojo select"},
    {"--thread-num", ""},
};

// Every word the root router accepts; the typo suggestion distances against
// this list.
constexpr const char* TOP_LEVEL_COMMANDS[] = {
    "cojo",
    "grm",
    "reml",
    "he",
    "mlma",
    "data",
    "fastgwa",
    "ld",
    "blup-snp",
    "simu",
    "hapmap-distance",
    "gsmr",
    "mtcojo",
    "erm",
    "ecojo",
    "paa",
    "ibc",
    "fst",
    "pc",
    "gwas-adj-pc",
    "fastbat",
    "mbat",
    "acat",
};

std::size_t edit_distance(const std::string& first, const std::string& second) {
    std::vector<std::size_t> previous(second.size() + 1);
    std::vector<std::size_t> current(second.size() + 1);
    for (std::size_t index = 0; index <= second.size(); ++index) previous[index] = index;
    for (std::size_t first_index = 1; first_index <= first.size(); ++first_index) {
        current[0] = first_index;
        for (std::size_t second_index = 1; second_index <= second.size(); ++second_index) {
            const std::size_t substitution =
                previous[second_index - 1] + (first[first_index - 1] == second[second_index - 1] ? 0 : 1);
            current[second_index] =
                std::min({previous[second_index] + 1, current[second_index - 1] + 1, substitution});
        }
        previous.swap(current);
    }
    return previous[second.size()];
}

// The nearest valid command within two edits; a word as short as the distance
// is excluded because every command would then be equally close to it.
std::string typo_suggestion(const std::string& command) {
    std::size_t best_distance = command.size() + 1;
    const char* best_command = nullptr;
    for (const char* candidate : TOP_LEVEL_COMMANDS) {
        const std::size_t distance = edit_distance(command, candidate);
        if (distance < best_distance) {
            best_distance = distance;
            best_command = candidate;
        }
    }
    if (best_command == nullptr || best_distance > 2 || best_distance >= command.size()) return "";
    return "\nDid you mean 'gcta " + std::string(best_command) + "'?";
}

// One hint for the first retired command spelling, plus the flag-only
// --thread-num rename whenever it appears.
std::string retired_flag_hint(const std::vector<std::string>& tokens) {
    std::string hint;
    bool thread_num_given = false;
    for (const std::string& token : tokens) {
        for (const RetiredFlagMapping& mapping : RETIRED_FLAG_MAPPINGS) {
            if (token != mapping.spelling_) continue;
            if (mapping.replacement_[0] == '\0') {
                thread_num_given = true;
                continue;
            }
            if (hint.empty()) {
                const std::string replacement(mapping.replacement_);
                hint = "\nHint: raw flag '" + token + "' was retired; use 'gcta " + replacement +
                       "' (see 'gcta " + replacement + " --help').";
            }
        }
    }
    if (thread_num_given) hint += "\nHint: raw flag '--thread-num' was retired; use '--threads'.";
    return hint;
}

void print_wrapped_flag_list(const std::vector<std::string_view>& flags) {
    constexpr std::size_t LINE_WIDTH = 80;
    std::size_t line_length = 2;
    bool first_on_line = true;
    std::cout << "  ";
    for (const std::string_view flag : flags) {
        if (!first_on_line && line_length + 1 + flag.size() > LINE_WIDTH) {
            std::cout << "\n  ";
            line_length = 2;
            first_on_line = true;
        }
        if (!first_on_line) {
            std::cout << ' ';
            ++line_length;
        }
        std::cout << flag;
        line_length += flag.size();
        first_on_line = false;
    }
    std::cout << '\n';
}

} // namespace

void print_version_banner() {
    LOGGER.m(0, "*******************************************************************");
    LOGGER.m(0, "* Genome-wide Complex Trait Analysis (GCTA)");
    LOGGER.m(0, fmt::format("* version {} {}", GCTA_VERSION, get_os_name()));
#if (defined __linux__ || defined __linux) && defined __GNUC__
    LOGGER.m(0, fmt::format("* Built at {} {}, by GCC {}.{}", __DATE__, __TIME__, __GNUC__, __GNUC_MINOR__));
#endif
    LOGGER.m(0, "* (C) 2010-present, Yang Lab, Westlake University");
    LOGGER.m(0, "* Please report bugs to Jian Yang <jian.yang@westlake.edu.cn>");
    LOGGER.m(0, "*******************************************************************");
}

void print_root_help() {
    const bool use_ansi_styles =
        infra::stdout_is_terminal() && !infra::terminal_styles().at(Logger::Type::Info).empty();
    const char* const style_start = use_ansi_styles ? "\033[1;3m" : "";
    const char* const style_reset = use_ansi_styles ? "\033[0m" : "";
    std::cout << "Usage: gcta <command> [options]\n"
                 "\n"
                 "Genotype data and relationship matrices:\n"
                 "  grm build|convert|write|merge|align|prune-big-k|pca [pcs]|cutoff|singleton <cutoff>|unify|subtract [options]\n"
                 "  data make-bed|freq|freq-v1|freq-x|recode|recode-transposed|sum-geno-x|raw-illumina|test-covar [options]\n"
                 "  ld matrix|blocks <snp-list>|prune <rsq>|score|score-multi <set-list>|score-region [size]|max-rsq [options]\n"
                 "  blup-snp <indi-blup-file> [options]\n"
                 "\n"
                 "Association analysis:\n"
                 "  cojo select|joint [options] | cojo cond <snp-list> [options] | cojo sblup <lambda> [options]\n"
                 "  mlma model [options] | mlma loco [options]\n"
                 "  fastgwa lr|mlm|exact|binary [options] | fastgwa load-model <model-prefix> [options]\n"
                 "  fastbat gene <ma> <gene-list> [options] | fastbat set <ma> <set-list> [options] | fastbat segment <ma> [size] [options]\n"
                 "  mbat gene <ma> <gene-list> [options] | mbat set <ma> <set-list> [options]\n"
                 "  acat [options]\n"
                 "\n"
                 "Heritability and variance components:\n"
                 "  reml univariate [options] | reml bivariate [trait1 trait2] [options]\n"
                 "  he univariate [options] | he bivariate [trait1 trait2] [options]\n"
                 "  ibc [options]\n"
                 "\n"
                 "Population genetics:\n"
                 "  paa <ancestral-file> [options]\n"
                 "  fst [options]\n"
                 "  pc load <pc-file> [options] | pc project <project-file> <pc-count> [options]\n"
                 "  gwas-adj-pc <pc-file> <list-file> [options]\n"
                 "  hapmap-distance <map-prefix> [options]\n"
                 "\n"
                 "Expression analysis:\n"
                 "  erm --efile <expression-file> [--algorithm 1|2|3] [--output-format binary|gz] --out <prefix> [options]\n"
                 "  ecojo select <summary-file> [options] | ecojo blup <summary-file> <lambda> [options]\n"
                 "\n"
                 "Mendelian randomization:\n"
                 "  gsmr <exposure-list> <outcome-list> [options]\n"
                 "  mtcojo <trait-list> [options]\n"
                 "\n"
                 "Simulation:\n"
                 "  simu qt [options] | simu cc <cases> <controls> [options]\n"
                 "\n"
                 "Options:\n"
                 "  -h, --help      Show this command list and exit\n"
                 "  -V, --version   Print the version and exit\n"
                 "  --config <file> Read options from an INI/TOML configuration file; pass it\n"
                 "                  after the command and, when present, the action\n"
                 "\n"
              << style_start
              << "Legacy raw --flag invocations (e.g., 'gcta --bfile data --make-grm --out out')\n"
                 "are also accepted and translated to the equivalent subcommand automatically."
              << style_reset
              << "\n"
                 "\n"
                 "Legacy raw flags:\n";
    print_wrapped_flag_list(legacy_raw_flags());
    std::cout << "\nCompatibility no-ops (accepted and ignored):\n";
    print_wrapped_flag_list(legacy_compatibility_noop_flags());
    std::cout << "\nSee https://yanglab.westlake.edu.cn/software/gcta/ for the full documentation.\n";
}

void print_version() {
    std::cout << "gcta " << GCTA_VERSION << "\n";
}

std::string unknown_command_hint(const std::string& command, int argc, char* argv[]) {
    std::vector<std::string> tokens;
    for (int index = 1; index < argc; ++index) tokens.emplace_back(argv[index]);
    const std::string retired = retired_flag_hint(tokens);
    if (!retired.empty()) return retired;
    if (command.empty() || command.front() == '-') return "";
    return typo_suggestion(command);
}

int run_next(int argc, char* argv[]) {
    if (argc < 2) {
        LOGGER.m(0, "Error: gcta requires a command; run gcta --help for the top-level commands");
        return 2;
    }
    const std::string command = argv[1];
    if (command == "--config" || command.rfind("--config=", 0) == 0) {
        LOGGER.m(0, "Error: --config requires a command and action; for example "
                    "'gcta grm build --config cfg.toml'");
        return 2;
    }
    if (is_legacy_flag_invocation(argc, argv)) {
        LegacyTranslateResult translated = translate_legacy_argv(argc, argv);
        if (!translated.ok_) {
            LOGGER.m(0, "Error: " + translated.error_message_);
            return 2;
        }
        std::vector<char*> translated_argv;
        translated_argv.reserve(translated.argv_.size());
        for (std::string& token : translated.argv_) translated_argv.push_back(token.data());
        return run_next(static_cast<int>(translated_argv.size()), translated_argv.data());
    }
    if (command == "cojo") return run_next_cojo(argc, argv);
    if (command == "grm") return run_next_grm(argc, argv);
    if (command == "reml") return run_next_reml(argc, argv);
    if (command == "he") return run_next_he(argc, argv);
    if (command == "mlma") return run_next_mlma(argc, argv);
    if (command == "data") return run_next_data(argc, argv);
    if (command == "fastgwa") return run_next_fastgwa(argc, argv);
    if (command == "paa" || command == "ibc" || command == "fst" || command == "pc" ||
        command == "gwas-adj-pc") {
        return run_next_population(argc, argv);
    }
    if (command == "fastbat" || command == "mbat" || command == "acat") return run_next_bat(argc, argv);
    if (command == "ld") return run_next_ld(argc, argv);
    if (command == "blup-snp") return run_next_blup_snp(argc, argv);
    if (command == "simu") return run_next_simu(argc, argv);
    if (command == "hapmap-distance") return run_next_hapmap_distance(argc, argv);
    if (command == "gsmr" || command == "mtcojo") return run_next_mr(argc, argv);
    if (command == "erm" || command == "ecojo") return run_next_eqtl(argc, argv);
    LOGGER.m(0, "Error: unknown command '" + command +
                    "'; run gcta --help for the top-level commands" +
                    unknown_command_hint(command, argc, argv));
    return 2;
}

} // namespace cli
