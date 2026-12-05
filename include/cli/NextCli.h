#pragma once

namespace cli {

// Entry point of the migration-period `next` family. argv[1] must be "next";
// the command word in argv[2] routes to the implemented families ("cojo",
// "grm", "reml", "he", "mlma", "data", "fastgwa", "ld", "blup-snp", "simu",
// "hapmap-distance", "gsmr", "mtcojo", "erm", "ecojo", population/PC and
// BAT/ACAT). Help and usage errors return before the log file is created;
// runtime failures keep the legacy diagnostics and exit code 1.
int run_next(int argc, char* argv[]);

} // namespace cli
