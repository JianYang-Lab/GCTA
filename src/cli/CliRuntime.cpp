#include "cli/CliRuntime.h"

#include "cli/DataCli.h"
#include "cli/NextOptions.h"
#include "cli/SharedLoaderOptions.h"

#include "data/individual/Geno.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"

#include "infra/environment.h"
#include "infra/Logger.h"
#include "infra/memory_info.h"
#include "infra/numeric_backend.h"
#include "infra/system_info.h"

#include "linalg/ExecutionContext.hpp"

#include <fmt/format.h>
#include <omp.h>

#include <cmath>
#include <cstdlib>
#include <ostream>
#include <stdexcept>
#include <string>

namespace {

// Printed where a valid command starts its run rather than at the top of
// main, so help and usage errors never announce an analysis that never
// starts. Terminal only, as the legacy lines were: the log keeps its
// content.
void print_run_start() {
    LOGGER.m(0, fmt::format("at {}.", get_local_time()), "Analysis started");
    LOGGER.m(0, fmt::format("Hostname: {}", get_host_name()));
    LOGGER.m(0, "");
}

gcta_linalg::BackendKind parse_backend(const std::string& device) {
    if (device == "cuda") return gcta_linalg::BackendKind::Cuda;
    if (device == "metal") return gcta_linalg::BackendKind::Metal;
    return gcta_linalg::BackendKind::Cpu;
}

} // namespace

namespace cli {

RuntimeScope::RuntimeScope(const RuntimeOptions& runtime) : verbose_(runtime.verbose_) {
    print_run_start();
    // The OpenMP team is always sized explicitly. Every backend always gets
    // the count (Accelerate ignores OMP_NUM_THREADS and still pins default
    // single-thread runs), while MKL overrides MKL_NUM_THREADS/MKL_DYNAMIC
    // only when threads_requested is true.
    bool threads_requested = runtime.threads_ > 0;
    int thread_num = runtime.threads_;
    if (thread_num <= 0) {
        thread_num = 1;
        char* thread_char = getenv("OMP_NUM_THREADS");
        if (thread_char != nullptr) {
            try {
                const int env_threads = std::stoi(thread_char);
                if (env_threads > 0) {
                    thread_num = env_threads;
                    threads_requested = true;
                }
            } catch (const std::exception&) {
                // Not a number or outside int: keep the single-thread default.
                ;
            }
        }
    }
    infra::set_environment("OMP_NUM_THREADS", std::to_string(thread_num));
    omp_set_dynamic(0);
    omp_set_num_threads(thread_num);
    numeric_backend::set_num_threads(thread_num, threads_requested);

    LOGGER.open(runtime.out_ + ".log");
    numeric_backend::initialize();
}

RuntimeScope::~RuntimeScope() {
    // The platform-specific counters live in src/infra/os/<os>/memory_info.cpp; here the
    // report simply depends on the peak resident size being readable, which
    // keeps platform checks out of the command layer.
    if (verbose_) {
        const int mem_peak = get_mem_peak_kb();
        if (mem_peak >= 0) {
            const int vm_peak = get_vm_peak_kb();
            if (vm_peak < 0) {
                // macOS records no peak virtual size. The run succeeded and its
                // peak resident size is known, so the report is not a warning.
                const float mem = roundf(1000.0 * mem_peak / 1024 / 1024) / 1000.0;
                LOGGER.setprecision(3);
                LOGGER << "Peak memory: " << mem << " GB; Virtual memory: unavailable." << std::endl;
            } else {
                float vmem = roundf(1000.0 * vm_peak / 1024 / 1024) / 1000.0;
                float mem = roundf(1000.0 * mem_peak / 1024 / 1024) / 1000.0;
                LOGGER.setprecision(3);
                LOGGER << "Peak memory: " << mem << " GB; Virtual memory: " << vmem << " GB." << std::endl;
            }
        }
    }
}

void configure_reference_input(const GenotypeInputOptions& input, double maf, double max_maf) {
    Pheno::InputOptions pheno_input;
    pheno_input.bfile_ = input.bfile_;
    pheno_input.mbfile_ = input.mbfile_;
    pheno_input.keep_file_ = input.keep_file_;
    pheno_input.remove_file_ = input.remove_file_;
    Pheno::configure_input(pheno_input);

    Marker::InputOptions marker_input;
    marker_input.bfile_ = input.bfile_;
    marker_input.mbfile_ = input.mbfile_;
    marker_input.extract_file_ = input.extract_file_;
    marker_input.exclude_file_ = input.exclude_file_;
    marker_input.update_ref_allele_file_ = input.update_ref_allele_file_;
    marker_input.chromosome_ = input.chr_;
    marker_input.autosome_ = input.autosome_;
    marker_input.autosome_num_ = input.autosome_num_;
    if (input.chr_ != 0 && input.autosome_) {
        LOGGER.w(0, "One of the CHR filtering criteria has been applied, which has been overridden by --chr");
    }
    Marker::configure_input(marker_input);

    Geno::InputOptions geno_input;
    geno_input.bfile_ = input.bfile_;
    geno_input.mbfile_ = input.mbfile_;
    geno_input.maf_ = maf;
    geno_input.max_maf_ = max_maf;
    geno_input.update_freq_file_ = input.update_freq_file_;
    Geno::configure_input(geno_input);
}

void apply_next_regions(const RegionFilterOptions& region, SharedLoaderOptions& data) {
    data.extract_snp_name_ = region.extract_snp_;
    data.exclude_snp_name_ = region.exclude_snp_;
    data.extract_region_chr_ = region.extract_region_chr_;
    data.extract_region_bp_ = region.extract_region_bp_;
    data.exclude_region_chr_ = region.exclude_region_chr_;
    data.exclude_region_bp_ = region.exclude_region_bp_;
    if (!region.extract_region_snp_.empty()) {
        data.extract_snp_name_ = region.extract_region_snp_;
        data.extract_region_wind_ = region.extract_region_snp_kb_ * 1000;
    }
    // One window per side, as in the legacy option parser: a window named on
    // one side must not widen the single-SNP spelling of the other side.
    if (!region.exclude_region_snp_.empty()) {
        data.exclude_snp_name_ = region.exclude_region_snp_;
        data.exclude_region_wind_ = region.exclude_region_snp_kb_ * 1000;
    }
    if (region.extract_region_kb_ > 0) data.extract_region_wind_ = region.extract_region_kb_ * 1000;
    if (region.exclude_region_kb_ > 0) data.exclude_region_wind_ = region.exclude_region_kb_ * 1000;
}

bool has_legacy_region_filter(const RegionFilterOptions& region) {
    return !region.extract_snp_.empty() || !region.exclude_snp_.empty() ||
           !region.extract_region_snp_.empty() || !region.exclude_region_snp_.empty() ||
           region.extract_region_chr_ > 0 || region.exclude_region_chr_ > 0;
}

Geno::DataOperationOptions geno_data_options(const DataCommand& command) {
    Geno::DataOperationOptions options;
    options.output_prefix_ = command.runtime_.out_;
    options.bfile_ = command.input_.bfile_;
    options.mbfile_ = command.input_.mbfile_;
    options.bim_file_ = command.input_.bim_file_;
    options.fam_file_ = command.input_.fam_file_;
    options.phenotype_file_ = command.pheno_.phenotype_file_;
    options.selected_trait_ = command.pheno_.selected_trait_;
    options.keep_file_ = command.input_.keep_file_;
    options.remove_file_ = command.input_.remove_file_;
    options.extract_file_ = command.input_.extract_file_;
    options.exclude_file_ = command.input_.exclude_file_;
    options.update_ref_allele_file_ = command.input_.update_ref_allele_file_;
    options.update_freq_file_ = command.input_.update_freq_file_;
    options.update_sex_file_ = command.input_.update_sex_file_;
    options.chr_start_ = command.input_.chr_;
    options.chr_end_ = command.input_.chr_end_;
    options.autosome_ = command.input_.autosome_;
    options.autosome_num_ = command.input_.autosome_num_;
    options.maf_ = command.input_.maf_;
    options.max_maf_ = command.input_.max_maf_ > 0.0 ? command.input_.max_maf_ : 0.5;
    options.geno_rate_ = command.geno_rate_;
    options.bgen_file_ = command.input_.bgen_file_;
    options.mbgen_file_ = command.input_.mbgen_file_;
    options.sample_file_ = command.input_.sample_file_;
    options.pfile_ = command.input_.pfile_;
    options.bpfile_ = command.input_.bpfile_;
    options.mpfile_ = command.input_.mpfile_;
    options.mbpfile_ = command.input_.mbpfile_;
    options.info_score_ = command.info_score_;
    options.dos_dc_ = command.dos_dc_;
    options.hard_call_thresh_ = command.hard_call_thresh_;
    options.dosage_call_ = command.dosage_call_;

    switch (command.action_) {
    case DataAction::MakeBed:
        options.operation_ = Geno::DataOperation::MakeBed;
        break;
    case DataAction::Frequency:
        options.operation_ = Geno::DataOperation::Frequency;
        break;
    case DataAction::FrequencyX:
        options.operation_ = Geno::DataOperation::FrequencyX;
        break;
    case DataAction::RecodeTransposed:
        if (command.recode_method_ == DataRecodeMethod::Nomiss) {
            options.operation_ = Geno::DataOperation::RecodeNomiss;
        } else if (command.recode_method_ == DataRecodeMethod::Std) {
            options.operation_ = Geno::DataOperation::RecodeStd;
        } else {
            options.operation_ = Geno::DataOperation::RecodeRaw;
        }
        break;
    case DataAction::SumGenoX:
        options.operation_ = Geno::DataOperation::SumGenoX;
        break;
    case DataAction::FrequencyV1:
    case DataAction::Recode:
    case DataAction::RawIllumina:
    case DataAction::TestCovar:
        LOGGER.e(0, "invalid data operation for the selected action");
        break;
    }
    return options;
}

std::string compute_device_description(const std::string& device, int device_id, const std::string& name) {
    const std::string reported_name = name.empty() ? "unknown" : name;
    if (device != "cuda" && device != "metal") {
        return "Compute device: cpu (" + reported_name + ")";
    }
    return "Compute device: " + device + " (gpu-id " + std::to_string(device_id) + ": " + reported_name + ")";
}

gcta_linalg::ExecutionContext device_execution_context(const std::string& device, int device_id) {
    gcta_linalg::ExecutionContext context;
    context.backend = parse_backend(device);
    context.device_id = device_id;
    gcta_linalg::require_backend(context);
    const std::string name = context.backend == gcta_linalg::BackendKind::Cpu ? get_cpu_name()
                                                                              : gcta_linalg::device_name(context);
    LOGGER.i(0, compute_device_description(device, device_id, name));
    return context;
}

} // namespace cli
