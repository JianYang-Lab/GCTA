#pragma once

#include "data/individual/Geno.h"

#include "linalg/ExecutionContext.hpp"

#include <string>

namespace cli {

struct DataCommand;
struct GenotypeInputOptions;
struct RegionFilterOptions;
struct RuntimeOptions;
struct SharedLoaderOptions;

// Prepares the process runtime of one typed-CLI run and, when that run passed
// --verbose, prints the legacy peak/virtual memory report when the scope ends.
//
// Construction first prints the `Analysis started` and `Hostname` lines to
// the terminal (never into the log), which is why help and usage errors,
// returning before a scope exists, never announce an analysis. It then pins
// the thread count the way the legacy main path did: the explicit --threads
// value wins, else OMP_NUM_THREADS, else 1; the choice is written into the
// environment before OpenMP reads it, and the log opens beside the output
// prefix. The typed family runners share this runtime setup, and its report
// replaces the file-global verbose flag of the old manual prepare/finish
// pairing.
class RuntimeScope {
  public:
    explicit RuntimeScope(const RuntimeOptions& runtime);
    ~RuntimeScope();

    RuntimeScope(const RuntimeScope&) = delete;
    RuntimeScope& operator=(const RuntimeScope&) = delete;

  private:
    bool verbose_;
};

// Configures the v2 reference-panel loaders from one typed genotype input
// slice, the way the GRM v2 construction does. The explicit --maf/--max-maf
// presence flags matter because the v2 Geno loader treats an explicit
// --maf 0 differently from omission.
void configure_reference_input(const GenotypeInputOptions& input, double maf, double max_maf);

// Applies the legacy region filters of one typed command to the shared
// loader state: one region window per side, as the legacy option parser keeps
// them, so a window never widens the other side's single-SNP spelling.
void apply_next_regions(const RegionFilterOptions& region, SharedLoaderOptions& data);

// Whether the typed command carries a legacy region filter that the v2
// data path does not accept, so the run must stay on the legacy loader.
bool has_legacy_region_filter(const RegionFilterOptions& region);

// Maps one typed data command onto the v2 Geno data-operation options; the
// v2 actions bypass the shared GenotypeData loader entirely.
Geno::DataOperationOptions geno_data_options(const DataCommand& command);

// Formats the single line reported for a compute device that passed its start
// check, e.g. "Compute device: cpu (Apple M2 Pro)" or
// "Compute device: cuda (gpu-id 1: NVIDIA GeForce RTX 4090)".
std::string compute_device_description(const std::string& device, int device_id, const std::string& name);

// Builds the ExecutionContext of a --device selection, checks it through
// gcta_linalg::require_backend, writes the Compute device: line to the terminal
// and the open log, and returns the context. A device that fails the check
// throws before any such line is written.
gcta_linalg::ExecutionContext device_execution_context(const std::string& device, int device_id);

} // namespace cli
