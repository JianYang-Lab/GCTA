// Router of the typed top-level entry. It dispatches on the command word in
// argv[1] and never parses family options itself; the legacy raw-flag path of
// gcta64 stays byte-identical and untouched.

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
#include "cli/MlmaCli.h"
#include "cli/MrCli.h"
#include "cli/PopulationCli.h"
#include "cli/RemlCli.h"
#include "cli/SimulationCli.h"

#include "infra/Logger.h"

#include <iostream>
#include <string>

namespace cli {
namespace {

// The typed command families of Phase 1, in root-help order. The typed words
// are the top-level entry of the new CLI; every word outside this list and
// the unmigrated legacy list belongs to the raw-flag legacy path.
constexpr const char* const TYPED_FAMILIES[] = {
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

// Legacy subcommand spellings whose families have not migrated to the typed
// entry yet; they still translate to raw flags in the legacy path.
constexpr const char* const UNMIGRATED_LEGACY_COMMANDS[] = {
    "make-grm",
    "greml",
    "pca",
    "pc-loading",
    "project-loading",
};

} // namespace

bool is_typed_family_command(int argc, char* argv[]) {
    if (argc < 2 || argv[1] == nullptr) return false;
    const std::string command(argv[1]);
    for (const char* const family : TYPED_FAMILIES) {
        if (command == family) return true;
    }
    return false;
}

bool is_unmigrated_legacy_command(const char* command) {
    if (command == nullptr) return false;
    const std::string word(command);
    for (const char* const legacy : UNMIGRATED_LEGACY_COMMANDS) {
        if (word == legacy) return true;
    }
    return false;
}

void print_root_help() {
    std::cout << "Usage: gcta64 <command> [options]\n"
                 "\n"
                 "Typed commands:\n"
                 "  cojo select|joint [options] | cojo cond <snplist> [options] | cojo sblup <lambda> [options]\n"
                 "  grm build|convert|write|merge|align|prune-big-k|pca|cutoff|singleton|unify|subtract [options]\n"
                 "  reml univariate [options] | reml bivariate [trait1 trait2] [options]\n"
                 "  he univariate [options] | he bivariate [trait1 trait2] [options]\n"
                 "  mlma model [options] | mlma loco [options]\n"
                 "  data make-bed|freq|freq-v1|freq-x|recode|recode-transposed|sum-geno-x|raw-illumina [options]\n"
                 "  fastgwa lr|mlm|exact|binary [options] | fastgwa load-model <model-prefix> [options]\n"
                 "  ld matrix|blocks <snplist>|prune <rsq>|score|score-multi <set-list>|score-region [size]|max-rsq [options]\n"
                 "  blup-snp <indi-blup-file> [options]\n"
                 "  simu qt [options] | simu cc <cases> <controls> [options]\n"
                 "  hapmap-distance <map-prefix> [options]\n"
                 "  gsmr <exposure-list> <outcome-list> [options]\n"
                 "  mtcojo <trait-list> [options]\n"
                 "  erm <expression-file> [options] | erm gz <expression-file> [options] | erm alg <1|2|3> <expression-file> [options]\n"
                 "  ecojo select <ma> [options] | ecojo blup <ma> <lambda> [options]\n"
                 "  paa <ancestral-file> [options]\n"
                 "  ibc [options]\n"
                 "  fst [options]\n"
                 "  pc load <pc-file> [options] | pc project <project-file> <pc-count> [options]\n"
                 "  gwas-adj-pc <pc-file> <list-file> [options]\n"
                 "  fastbat gene|set|segment [options]\n"
                 "  mbat gene|set [options]\n"
                 "  acat [options]\n"
                 "\n"
                 "Legacy subcommands (make-grm, greml, pca, pc-loading, project-loading) and the raw\n"
                 "--flag interface remain available; see https://yanglab.westlake.edu.cn/software/gcta/\n";
}

int run_next(int argc, char* argv[]) {
    if (argc < 2) {
        LOGGER.m(0, "Error: gcta64 requires a command; run gcta64 --help for the top-level commands");
        return 2;
    }
    const std::string command = argv[1];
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
    LOGGER.m(0, "Error: unknown command '" + command + "'; run gcta64 --help for the top-level commands");
    return 2;
}

} // namespace cli
