#pragma once

namespace cli {

// Closes one successful new-CLI typed run and returns its exit code: with the
// shared --verbose runtime option it prints the same peak and virtual memory
// report as the legacy main path. Every run_next_* family route calls it
// after its runner; help output, usage errors and the independent ACAT
// early-exit return before it, so they never print the report.
int finish_next(int exit_code);

struct BatCommand;
struct BlupSnpCommand;
struct CojoCommand;
struct DataCommand;
struct FastGwaCommand;
struct GrmCommand;
struct HeCommand;
struct HapmapDistanceCommand;
struct LdCommand;
struct MlmaCommand;
struct PopulationCommand;
struct RemlCommand;
struct SimulationCommand;
} // namespace cli

// Parses the legacy (version 1) command line and runs the requested analysis.
void option(int option_num, char* option_str[]);

// Runs one parsed new-CLI COJO command: it fills the shared data-layer state,
// reads the PLINK files through the loader used by the legacy path and feeds
// COJOWorkflow directly. Runtime errors keep the legacy diagnostics and exit
// code; usage errors never reach this function.
void run_cojo_command(const cli::CojoCommand& command);

// Runs the independent SNP-prediction command through SNPBLUPWorkflow after
// the shared PLINK/dosage loader; it never invokes REML or data conversion.
void run_blup_snp_command(const cli::BlupSnpCommand& command);

// Runs one parsed new-CLI GRM command through its existing construction,
// manipulation or v2 operation. Default build uses the same shared loader as
// the legacy path; explicit partition/sparse modifiers select the typed v2
// BLAS module. Runtime errors keep their diagnostics and exit code; usage
// errors never reach this function.
void run_grm_command(const cli::GrmCommand& command);

// Runs one parsed new-CLI REML command through univariate_reml_workflow
// directly; the REML workflows read their GRM inputs themselves, so no
// bfile-based genotype loading happens on this path. Runtime errors keep the
// legacy diagnostics and exit code; usage errors never reach this function.
void run_reml_command(const cli::RemlCommand& command);

// Runs one parsed new-CLI HE command through he_analysis::run_univariate or
// run_bivariate directly, like the legacy --HEreg/--HEreg-bivar dispatch; the
// HE regressions read their binary GRM streams themselves. Runtime errors
// keep the legacy diagnostics and exit code; usage errors never reach this
// function.
void run_he_command(const cli::HeCommand& command);

// Runs one parsed new-CLI MLMA command through MLMAWorkflow::run or
// run_loco directly, like the legacy --mlma/--mlma-loco dispatch; the PLINK
// genotype input is loaded through the shared loader the legacy path uses,
// and the workflow constructs the GRM itself when no GRM input is given.
// Runtime errors keep the legacy diagnostics and exit code; usage errors
// never reach this function.
void run_mlma_command(const cli::MlmaCommand& command);

// Runs one parsed fastGWA command through FastFAM and its typed v2 readers.
// Usage errors never reach this function; runtime failures keep exit code 1.
void run_fastgwa_command(const cli::FastGwaCommand& command);

// Runs one parsed population/PC command through the shared PLINK loader and
// its existing workflow. Usage errors never reach this function.
void run_population_command(const cli::PopulationCommand& command);

// Runs one parsed fastBAT/mBAT command through the shared PLINK loader and its
// existing workflow; ACAT is dispatched directly by run_next_bat instead.
void run_bat_command(const cli::BatCommand& command);

void run_ld_command(const cli::LdCommand& command);

void run_simulation_command(const cli::SimulationCommand& command);

void run_hapmap_distance_command(const cli::HapmapDistanceCommand& command);

// Runs one parsed data command through the existing v2 module, shared legacy
// loader/writers or raw Illumina converter. No legacy argv is constructed.
void run_data_command(const cli::DataCommand& command);
