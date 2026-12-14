#pragma once

#include "cli/NextOptions.h"
#include "cli/RemlOptions.h"

namespace cli {

// The MLMA actions of the new CLI. They cover the legacy --mlma and
// --mlma-loco triggers; the REML fits and the HE regressions stay in their
// own families and are not part of this action.
enum class MlmaAction {
    Model,
    Loco,
};

// Typed configuration of one `mlma model` or `mlma loco` run. The
// parser fills it directly; the runner maps it onto MLMAWorkflow::Options
// without a legacy argv detour. MLMA is the only genotype-data family of the
// typed families: the PLINK genotype input (--bfile xor --mbfile, the shared
// keep/remove/marker filters applied by the shared loader) is required,
// because without a GRM the workflow constructs it from those genotypes. The
// GRM input (--grm xor --mgrm) is therefore optional; --input-format spells
// the binary/gz format of the GRM files and --subtract-grm pairs with --grm.
// --inbred is the construction mode of the built GRM, so it is rejected
// beside a GRM input, exactly like --input-format is rejected without one.
// The manipulation options the legacy MLMA dispatch warned are disabled
// (--grm-cutoff, --grm-adj, --dc, --update-sex) and the REML-only solver
// fields (likelihood-ratio pair, bending/diag-one, output-trigger flags) are
// not offered. --no-adjust-covariates merges the legacy --mlma-no-adj-covar
// and --mlma-no-preadj-covar spellings, which set the same workflow field.
struct MlmaCommand {
    MlmaAction action_ = MlmaAction::Model;
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    DosageInputOptions dosage_;
    RegionFilterOptions region_;
    GrmInputOptions grm_;
    PhenoCovarOptions pheno_;
    RemlSolverOptions solver_;

    // MLMA slice: the secondary GRM of the subtraction pair (legacy
    // --mlma-subtract-grm), the GRM construction mode of the internal GRM
    // (legacy --make-grm-inbred) and the covariate pre-adjustment switch.
    std::string subtract_grm_file_;
    bool inbred_ = false;
    bool no_adjust_covariates_ = false;

    // Association-scan device: the shared --device/--gpu-id spelling of the
    // typed families. cpu (the default) keeps the pinned CPU code path; cuda
    // and metal run the batched FP32 scan.
    std::string device_ = "cpu";
    int gpu_id_ = 0;
};

// Result of parsing one `mlma` command line. should_run_ is false for
// --help (exit_code_ = 0, help_text_ set) and usage errors (exit_code_ = 2,
// error_message_ set); both come back before the log file is created or any
// data is read.
struct MlmaParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    MlmaCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Parses `mlma <action> ...` (argv[0] is the command word, as in
// parse_mlma_command(argc - 1, argv + 1) for `gcta mlma ...`). Pure
// parsing: it never touches the logger, the thread state or the data files.
MlmaParseResult parse_mlma_command(int argc, char* argv[]);

// Runs the typed `mlma` family. argv[1] must be "mlma"; help and usage errors
// return before the log file is
// created, runtime failures keep the legacy diagnostics and exit code 1.
int run_next_mlma(int argc, char* argv[]);

} // namespace cli
