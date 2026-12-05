#pragma once

namespace cli {
struct CojoCommand;
struct GrmCommand;
struct HeCommand;
struct RemlCommand;
} // namespace cli

// Parses the legacy (version 1) command line and runs the requested analysis.
void option(int option_num, char* option_str[]);

// Runs one parsed new-CLI COJO command: it fills the shared data-layer state,
// reads the PLINK files through the loader used by the legacy path and feeds
// COJOWorkflow directly. Runtime errors keep the legacy diagnostics and exit
// code; usage errors never reach this function.
void run_cojo_command(const cli::CojoCommand& command);

// Runs one parsed new-CLI GRM build command through the same shared loader
// and GRMConstructionWorkflow the legacy path uses. Runtime errors keep the
// legacy diagnostics and exit code; usage errors never reach this function.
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
