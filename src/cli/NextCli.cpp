// Router of the migration-period `next` entry point. It dispatches on the
// command word and never parses family options itself; the legacy raw-flag
// path of gcta64 stays byte-identical and untouched.

#include "cli/NextCli.h"

#include "cli/BatCli.h"
#include "cli/CojoCli.h"
#include "cli/GrmCli.h"
#include "cli/HeCli.h"
#include "cli/MlmaCli.h"
#include "cli/PopulationCli.h"
#include "cli/RemlCli.h"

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
                    "gcta64 next paa <ancestral-file> [options] | gcta64 next ibc [options] | "
                    "gcta64 next fst [options] | gcta64 next pc load|project [options] | "
                    "gcta64 next gwas-adj-pc <pc-file> <list-file> [options] | "
                    "gcta64 next fastbat gene|set|segment [options] | "
                    "gcta64 next mbat gene|set [options] | gcta64 next acat [options]");
        return 2;
    }
    const std::string command = argv[2];
    if (command == "cojo") return run_next_cojo(argc, argv);
    if (command == "grm") return run_next_grm(argc, argv);
    if (command == "reml") return run_next_reml(argc, argv);
    if (command == "he") return run_next_he(argc, argv);
    if (command == "mlma") return run_next_mlma(argc, argv);
    if (command == "paa" || command == "ibc" || command == "fst" || command == "pc" ||
        command == "gwas-adj-pc") {
        return run_next_population(argc, argv);
    }
    if (command == "fastbat" || command == "mbat" || command == "acat") return run_next_bat(argc, argv);
    LOGGER.m(0, "Error: next requires a cojo, grm, reml, he, mlma, population/PC or BAT/ACAT command: "
                "gcta64 next cojo select|joint|cond|sblup [options] | "
                "gcta64 next grm <command> [options] | gcta64 next reml univariate [options] | "
                "gcta64 next he univariate [options] | gcta64 next mlma model [options] | "
                "gcta64 next paa|ibc|fst [options] | gcta64 next pc load|project [options] | "
                "gcta64 next gwas-adj-pc <pc-file> <list-file> [options] | "
                "gcta64 next fastbat gene|set|segment [options] | "
                "gcta64 next mbat gene|set [options] | gcta64 next acat [options]");
    return 2;
}

} // namespace cli
