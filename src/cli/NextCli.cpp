// Router of the migration-period `next` entry point. It dispatches on the
// command word and never parses family options itself; the legacy raw-flag
// path of gcta64 stays byte-identical and untouched.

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

#include <string>

namespace cli {

int run_next(int argc, char* argv[]) {
    if (argc < 3) {
        LOGGER.m(0, "Error: next requires a command: "
                    "gcta64 next cojo select|joint [options] | gcta64 next cojo cond <snplist> "
                    "[options] | gcta64 next cojo sblup <lambda> [options] | "
                    "gcta64 next grm <command> [options] | gcta64 next reml univariate [options] | "
                    "gcta64 next he univariate [options] | gcta64 next mlma model [options] | "
                    "gcta64 next fastgwa lr|mlm|exact|binary|load-model [options] | "
                    "gcta64 next paa <ancestral-file> [options] | gcta64 next ibc [options] | "
                    "gcta64 next fst [options] | gcta64 next pc load|project [options] | "
                    "gcta64 next gwas-adj-pc <pc-file> <list-file> [options] | "
                    "gcta64 next fastbat gene|set|segment [options] | "
                    "gcta64 next mbat gene|set [options] | gcta64 next acat [options] | "
                    "gcta64 next ld matrix|blocks|prune|score|score-multi|score-region|max-rsq [options] | "
                    "gcta64 next blup-snp <indi-blup-file> [options] | "
                    "gcta64 next simu qt|cc [options] | gcta64 next data <command> [options] | "
                    "gcta64 next hapmap-distance <map-prefix> [options] | "
                    "gcta64 next gsmr <exposure-list> <outcome-list> [options] | "
                    "gcta64 next mtcojo <trait-list> [options] | gcta64 next erm [options] | "
                    "gcta64 next ecojo select|blup [options]");
        return 2;
    }
    const std::string command = argv[2];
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
    LOGGER.m(0, "Error: next requires a known command family");
    return 2;
}

} // namespace cli
