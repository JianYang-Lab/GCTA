#include "cli/TypedRunners.h"

#include "analysis/cojo/COJOWorkflow.h"
#include "analysis/eqtl/ECOJO.h"
#include "analysis/eqtl/ERM.h"
#include "analysis/fastbat/MBATWorkflow.h"
#include "analysis/fastbat/SBATWorkflow.h"
#include "analysis/fastbat/acat.hpp"
#include "analysis/fastgwa/FastFAM.h"
#include "analysis/grm/GRM.h"
#include "analysis/grm/GRMAlignment.h"
#include "analysis/grm/GRMConstructionWorkflow.h"
#include "analysis/grm/GRMConversion.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/grm/GRMWorkflow.h"
#include "analysis/he/HEAnalysis.h"
#include "analysis/ld/LD.h"
#include "analysis/ld/LDWorkflow.h"
#include "analysis/mendelian_randomization/GSMR.h"
#include "analysis/mendelian_randomization/MTCOJO.h"
#include "analysis/mlma/MLMAWorkflow.h"
#include "analysis/pca/PCAdjustWorkflow.h"
#include "analysis/pca/PCProjectWorkflow.h"
#include "analysis/population/GeneticDistance.h"
#include "analysis/population/PopulationWorkflow.h"
#include "analysis/reml/BivariateREMLWorkflow.h"
#include "analysis/reml/SNPBLUPWorkflow.h"
#include "analysis/reml/UnivariateREMLWorkflow.h"
#include "analysis/simulation/GWASSimulationWorkflow.h"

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
#include "cli/NextOptions.h"
#include "cli/PopulationCli.h"
#include "cli/RemlCli.h"
#include "cli/SharedLoaderOptions.h"
#include "cli/SimulationCli.h"

#include "data/individual/Geno.h"
#include "data/individual/GenotypeData.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"
#include "data/individual/formats/RawIllumina.h"

#include "infra/file_utils.h"
#include "infra/Logger.h"
#include "infra/memory_info.h"
#include "infra/numeric_backend.h"
#include "infra/random_normal.h"

#include <omp.h>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

// Shared MAF fallback of the legacy summary-statistics workflows; the typed
// runners reuse the same constant as the legacy dispatch helpers.
constexpr double FREQ_THRESH = 0.2;

// Whether the current next run passed --verbose. prepare_next_runtime records
// it and cli::finish_next consumes it, because the runner signatures carry
// only the typed commands.
bool next_verbose_report = false;

// Prepares the process runtime for one typed-CLI run: the explicit
// --threads value wins, else OMP_NUM_THREADS, else 1; the choice is pinned
// into the environment before OpenMP reads it and the log opens beside the
// output prefix. The typed family runners share this runtime setup.
void prepare_next_runtime(const std::string& out, int threads, bool verbose) {
    next_verbose_report = verbose;
    int thread_num = threads;
    if (thread_num <= 0) {
        thread_num = 1;
        char* thread_char = getenv("OMP_NUM_THREADS");
        if (thread_char != nullptr) {
            try {
                const int env_threads = std::stoi(thread_char);
                if (env_threads > 0) thread_num = env_threads;
            } catch (std::invalid_argument&) {
                ;
            }
        }
    }
    #ifdef _WIN32
    _putenv_s("OMP_NUM_THREADS", std::to_string(thread_num).c_str());
    #elif defined __linux__ || defined __APPLE__
    setenv("OMP_NUM_THREADS", std::to_string(thread_num).c_str(), 1);
    #else
        #error Only Windows, Mac and Linux are supported.
    #endif
    omp_set_num_threads(thread_num);

    LOGGER.open(out + ".log");
    numeric_backend::initialize();
}

// Configures the v2 reference-panel loaders from one typed genotype input
// slice, the way the GRM v2 construction does. The explicit --maf/--max-maf
// presence flags matter because the v2 Geno loader treats an explicit
// --maf 0 differently from omission.
void configure_reference_input(const cli::GenotypeInputOptions& input, double maf, double max_maf) {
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

void configure_mr_reference(const cli::MrCommand& command) {
    configure_reference_input(command.input_, command.maf_given_ ? command.input_.maf_ : 0.0,
                              command.max_maf_given_ ? command.input_.max_maf_ : 0.5);
}

void configure_ld_matrix(const cli::LdCommand& command) {
    configure_reference_input(command.input_, command.maf_given_ ? command.input_.maf_ : 0.0,
                              command.max_maf_given_ ? command.input_.max_maf_ : 0.5);
}

void run_ld_matrix_command(const cli::LdCommand& command) {
    configure_ld_matrix(command);
    LD::Options options;
    options.output_file_ = command.runtime_.out_ + ".zld";
    options.window_kb_ = command.matrix_window_kb_;
    options.r2_ = command.r2_;
    LD::process_main(options);
}

void apply_next_regions(const cli::DataRegionOptions& region, cli::SharedLoaderOptions& data) {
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
    if (!region.exclude_region_snp_.empty()) {
        data.exclude_snp_name_ = region.exclude_region_snp_;
        data.extract_region_wind_ = region.exclude_region_snp_kb_ * 1000;
    }
    if (region.extract_region_kb_ > 0) data.extract_region_wind_ = region.extract_region_kb_ * 1000;
    if (region.exclude_region_kb_ > 0) data.extract_region_wind_ = region.exclude_region_kb_ * 1000;
}

bool has_legacy_region_filter(const cli::DataRegionOptions& region) {
    return !region.extract_snp_.empty() || !region.exclude_snp_.empty() ||
           !region.extract_region_snp_.empty() || !region.exclude_region_snp_.empty() ||
           region.extract_region_chr_ > 0 || region.exclude_region_chr_ > 0;
}

Geno::DataOperationOptions geno_data_options(const cli::DataCommand& command) {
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
    case cli::DataAction::MakeBed:
        options.operation_ = Geno::DataOperation::MakeBed;
        break;
    case cli::DataAction::Frequency:
        options.operation_ = Geno::DataOperation::Frequency;
        break;
    case cli::DataAction::FrequencyX:
        options.operation_ = Geno::DataOperation::FrequencyX;
        break;
    case cli::DataAction::RecodeTransposed:
        if (command.recode_method_ == cli::DataRecodeMethod::Nomiss) {
            options.operation_ = Geno::DataOperation::RecodeNomiss;
        } else if (command.recode_method_ == cli::DataRecodeMethod::Std) {
            options.operation_ = Geno::DataOperation::RecodeStd;
        } else {
            options.operation_ = Geno::DataOperation::RecodeRaw;
        }
        break;
    case cli::DataAction::SumGenoX:
        options.operation_ = Geno::DataOperation::SumGenoX;
        break;
    case cli::DataAction::FrequencyV1:
    case cli::DataAction::Recode:
    case cli::DataAction::RawIllumina:
        LOGGER.e(0, "invalid v2 data operation");
        break;
    }
    return options;
}

std::string expand_fastgwa_file_list(const std::string& flag, const std::string& list_file,
                                     const std::string& suffix) {
    std::map<std::string, std::vector<std::string>> input{{flag, {list_file}}};
    std::map<std::string, std::string> expanded;
    add_m_file_lists_option("files", suffix, flag, input, expanded);
    return expanded.at("files");
}

// The bivariate mapping mirrors the legacy --reml-bivar dispatch field for
// field; the likelihood-ratio test has no bivariate workflow fields and the
// legacy entry point always ran without it.
void run_bivariate_reml_command(const cli::RemlCommand& command) {
    bivariate_reml_workflow::Options options;
    options.grm_file_ = command.grm_.grm_file_;
    options.multi_grm_ = command.grm_.multi_grm_;
    options.input_binary_ = command.grm_.input_binary_;
    options.phenotype_file_ = command.pheno_.phenotype_file_;
    options.selected_trait_ = command.pheno_.selected_trait_;
    options.second_trait_ = command.second_trait_;
    options.quantitative_covariate_file_ = command.pheno_.quantitative_covariate_file_;
    options.covariate_file_ = command.pheno_.covariate_file_;
    options.keep_file_ = command.grm_.keep_file_;
    options.remove_file_ = command.grm_.remove_file_;
    options.sex_file_ = command.grm_.sex_file_;
    options.cutoff_ = command.grm_.cutoff_;
    options.adjustment_factor_ = command.grm_.adjustment_factor_;
    options.dosage_compensation_ = command.grm_.dosage_compensation_;
    options.predict_random_effects_ = command.solver_.predict_random_effects_;
    options.estimate_fixed_effects_ = command.solver_.estimate_fixed_effects_;
    options.estimate_fixed_effect_variance_ = command.solver_.estimate_fixed_effect_variance_;
    options.reml_method_ = command.solver_.algorithm_;
    options.max_iterations_ = command.solver_.max_iterations_;
    options.inversion_.method_ = command.solver_.inversion_method_;
    options.inversion_.diagonal_adjustment_ = command.solver_.diagonal_adjustment_;
    options.inversion_.diagonal_multiplier_ = command.solver_.diagonal_multiplier_;
    options.prior_proportions_ = command.solver_.prior_proportions_;
    options.prior_variances_ = command.solver_.prior_variances_;
    options.prevalence_ = command.prevalence_;
    options.second_prevalence_ = command.second_prevalence_;
    options.no_constraint_ = command.solver_.no_constraint_;
    options.ignore_residual_covariance_ = command.ignore_residual_covariance_;
    options.fixed_correlation_values_ = command.fixed_correlation_values_;
    options.no_correlation_constraint_ = command.no_correlation_constraint_;
    options.fixed_variance_ = command.solver_.fixed_variance_;
    options.force_converge_ = command.solver_.force_converge_;
    options.no_converge_ = command.solver_.no_converge_;
    options.allow_constrained_run_ = command.solver_.allow_constrained_run_;
    options.cross_validation_ = command.solver_.cross_validation_;
    options.output_prefix_ = command.runtime_.out_;
    bivariate_reml_workflow::run(options);
}

} // namespace

// Closes one successful typed-family run: with --verbose it prints the same
// peak and virtual memory report as the legacy main path, then returns the
// run's exit code. Help output, usage errors and the independent ACAT
// early-exit return before this point, so they never print the report.
int cli::finish_next(int exit_code) {
    // The platform-specific counters live in infra/memory_info.cpp; here the
    // report simply depends on the peak resident size being readable, which
    // keeps platform checks out of the command layer.
    if (next_verbose_report && get_mem_peak_kb() >= 0) {
        const int vm_peak = get_vm_peak_kb();
        const int mem_peak = get_mem_peak_kb();
        if (vm_peak < 0 || mem_peak < 0) {
            const std::string mem_text = mem_peak < 0 ? "unavailable" : std::to_string(mem_peak) + " KiB";
            const std::string vm_text = vm_peak < 0 ? "unavailable" : std::to_string(vm_peak) + " KiB";
            LOGGER.w(0, "Peak memory: " + mem_text + "; Virtual memory: " + vm_text + ".");
        } else {
            float vmem = roundf(1000.0 * vm_peak / 1024 / 1024) / 1000.0;
            float mem = roundf(1000.0 * mem_peak / 1024 / 1024) / 1000.0;
            LOGGER.setprecision(3);
            LOGGER << "Peak memory: " << mem << " GB; Virtual memory: " << vmem << " GB." << std::endl;
        }
    }
    return exit_code;
}

int cli::run_next_blup_snp(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "blup-snp") {
        LOGGER.m(0, "Error: blup-snp requires gcta64 blup-snp <indi-blup-file> [options]");
        return 2;
    }
    const cli::BlupSnpParseResult parsed = cli::parse_blup_snp_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_blup_snp_command(parsed.command_);
    return finish_next(0);
}

int cli::run_next_cojo(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "cojo") {
        LOGGER.m(0, "Error: cojo requires a command: "
                    "gcta64 cojo select|joint [options] | gcta64 cojo cond <snplist> "
                    "[options] | gcta64 cojo sblup <lambda> [options]");
        return 2;
    }
    const cli::CojoParseResult parsed = cli::parse_cojo_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }

    // Help and usage errors returned above; from here on the run behaves like
    // the legacy dispatch with the log beside the output prefix.
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_cojo_command(parsed.command_);
    return finish_next(0);
}

int cli::run_next_grm(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "grm") {
        LOGGER.m(0, "Error: grm requires a command: gcta64 grm <command> [options]");
        return 2;
    }
    const cli::GrmParseResult parsed = cli::parse_grm_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }

    // Help and usage errors returned above; from here on the run behaves like
    // the legacy dispatch with the log beside the output prefix.
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_grm_command(parsed.command_);
    return finish_next(0);
}

int cli::run_next_reml(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "reml") {
        LOGGER.m(0, "Error: reml requires a command: "
                    "gcta64 reml univariate [options] | gcta64 reml bivariate "
                    "[trait1 trait2] [options]");
        return 2;
    }
    const cli::RemlParseResult parsed = cli::parse_reml_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }

    // Help and usage errors returned above; from here on the run behaves like
    // the legacy dispatch with the log beside the output prefix.
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_reml_command(parsed.command_);
    return finish_next(0);
}

int cli::run_next_he(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "he") {
        LOGGER.m(0, "Error: he requires a command: "
                    "gcta64 he univariate [options] | gcta64 he bivariate "
                    "[trait1 trait2] [options]");
        return 2;
    }
    const cli::HeParseResult parsed = cli::parse_he_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }

    // Help and usage errors returned above; from here on the run behaves like
    // the legacy dispatch with the log beside the output prefix.
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_he_command(parsed.command_);
    return finish_next(0);
}

int cli::run_next_mlma(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "mlma") {
        LOGGER.m(0, "Error: mlma requires a command: "
                    "gcta64 mlma model [options] | gcta64 mlma loco [options]");
        return 2;
    }
    const cli::MlmaParseResult parsed = cli::parse_mlma_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }

    // Help and usage errors returned above; from here on the run behaves like
    // the legacy dispatch with the log beside the output prefix.
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_mlma_command(parsed.command_);
    return finish_next(0);
}

int cli::run_next_fastgwa(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "fastgwa") {
        LOGGER.m(0, "Error: fastgwa requires a command: "
                    "gcta64 fastgwa lr|mlm|exact|binary [options] | "
                    "gcta64 fastgwa load-model <model-prefix> [options]");
        return 2;
    }
    const cli::FastGwaParseResult parsed = cli::parse_fastgwa_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }

    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_fastgwa_command(parsed.command_);
    return finish_next(0);
}

int cli::run_next_population(int argc, char* argv[]) {
    const cli::PopulationParseResult parsed = cli::parse_population_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }

    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_population_command(parsed.command_);
    return finish_next(0);
}

int cli::run_next_bat(int argc, char* argv[]) {
    const cli::BatParseResult parsed = cli::parse_bat_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }

    if (parsed.command_.action_ == cli::BatAction::Acat) {
        acat_func(parsed.command_.gene_list_file_.c_str(), parsed.command_.snp_list_file_.c_str(),
                  parsed.command_.max_maf_, parsed.command_.min_mac_, parsed.command_.window_size_,
                  parsed.command_.runtime_.out_.c_str());
        return 0;
    }

    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_bat_command(parsed.command_);
    return finish_next(0);
}

void run_population_command(const cli::PopulationCommand& command) {
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    apply_next_autosome(loader);

    GenotypeData genotype_data(loader.autosome_num_, loader.rm_high_ld_cutoff_, loader.out_);
    if (command.action_ == cli::PopulationAction::Fst && !command.dosage_.dose_file_.empty()) {
        // The raw --fst dispatch accepted the dosage sources, but the Fst
        // statistics read the hard-call genotype matrix that dosage files do
        // not provide (the raw path wrote an empty table). Report it instead
        // of dereferencing the missing matrix.
        LOGGER.e(0, "the Fst test needs hard-call genotypes; dosage input does not support it.");
    }
    if (!command.dosage_.dose_file_.empty()) {
        read_next_genotypes(command.dosage_, loader, genotype_data);
    } else {
        read_bfile_genotypes(loader, genotype_data);
    }

    if (command.action_ == cli::PopulationAction::Paa || command.action_ == cli::PopulationAction::Ibc ||
        command.action_ == cli::PopulationAction::Fst) {
        PopulationWorkflow::Options options;
        options.operation_ = command.action_ == cli::PopulationAction::Paa   ? PopulationWorkflow::Operation::Paa
                             : command.action_ == cli::PopulationAction::Ibc ? PopulationWorkflow::Operation::Ibc
                                                                             : PopulationWorkflow::Operation::Fst;
        options.ancestral_allele_file_ = command.ancestral_allele_file_;
        options.include_all_ = command.include_all_;
        options.subpopulation_file_ = command.subpopulation_file_;
        PopulationWorkflow workflow(std::move(genotype_data), std::move(options));
        workflow.run();
        return;
    }

    if (command.action_ == cli::PopulationAction::GwasAdjustPc) {
        PCAdjustWorkflow::Options options;
        options.list_file_ = command.list_file_;
        options.pc_file_ = command.pc_file_;
        options.frequency_threshold_ = FREQ_THRESH;
        options.window_size_ = command.window_kb_;
        PCAdjustWorkflow workflow(std::move(genotype_data), std::move(options));
        workflow.run();
        return;
    }

    PCProjectWorkflow::Options options;
    options.operation_ = command.action_ == cli::PopulationAction::PcLoad ? PCProjectWorkflow::Operation::PcLoading
                                                                          : PCProjectWorkflow::Operation::Project;
    options.pc_file_ = command.pc_file_;
    options.project_file_ = command.project_file_;
    options.project_n_ = command.project_n_;
    PCProjectWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}

void run_bat_command(const cli::BatCommand& command) {
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    apply_next_autosome(loader);

    GenotypeData genotype_data(loader.autosome_num_, loader.rm_high_ld_cutoff_, loader.out_);
    read_bfile_genotypes(loader, genotype_data);

    if (command.action_ == cli::BatAction::FastBatGene || command.action_ == cli::BatAction::FastBatSet ||
        command.action_ == cli::BatAction::FastBatSegment) {
        SBATWorkflow::Options options;
        options.operation_ = command.action_ == cli::BatAction::FastBatGene  ? SBATWorkflow::Operation::Gene
                             : command.action_ == cli::BatAction::FastBatSet ? SBATWorkflow::Operation::Set
                                                                             : SBATWorkflow::Operation::Segment;
        options.summary_file_ = command.summary_file_;
        options.gene_annotation_file_ = command.gene_annotation_file_;
        options.snpset_file_ = command.snpset_file_;
        options.window_size_ = command.window_kb_ * 1000;
        options.segment_size_ = command.segment_size_kb_ * 1000;
        options.ld_cutoff_ = std::sqrt(command.ld_rsq_cutoff_);
        options.write_snpset_ = command.write_snpset_;
        options.genomic_control_ = command.genomic_control_;
        options.genomic_control_value_ = command.genomic_control_value_;
        options.frequency_threshold_ = FREQ_THRESH;
        SBATWorkflow workflow(std::move(genotype_data), std::move(options));
        workflow.run();
        return;
    }

    if (command.action_ == cli::BatAction::Acat) LOGGER.e(0, "ACAT does not use the genotype workflow runner");

    MBATWorkflow::Options options;
    options.operation_ = command.action_ == cli::BatAction::MBatGene ? MBATWorkflow::Operation::Gene
                                                                     : MBATWorkflow::Operation::Set;
    options.summary_file_ = command.summary_file_;
    options.gene_annotation_file_ = command.gene_annotation_file_;
    options.snpset_file_ = command.snpset_file_;
    options.window_size_ = command.window_kb_ * 1000;
    options.svd_gamma_ = command.svd_gamma_;
    options.ld_cutoff_ = std::sqrt(command.ld_rsq_cutoff_);
    options.write_snpset_ = command.write_snpset_;
    options.print_all_p_ = command.print_all_p_;
    options.genomic_control_ = command.genomic_control_;
    options.genomic_control_value_ = command.genomic_control_value_;
    options.frequency_threshold_ = FREQ_THRESH;
    MBATWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}

int cli::run_next_ld(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "ld") {
        LOGGER.m(0, "Error: ld requires a command");
        return 2;
    }
    const cli::LdParseResult parsed = cli::parse_ld_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    if (parsed.command_.action_ == cli::LdAction::Matrix) run_ld_matrix_command(parsed.command_);
    else run_ld_command(parsed.command_);
    return finish_next(0);
}

int cli::run_next_simu(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "simu") {
        LOGGER.m(0, "Error: simu requires a command: gcta64 simu qt|cc [options]");
        return 2;
    }
    const cli::SimulationParseResult parsed = cli::parse_simulation_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_simulation_command(parsed.command_);
    return finish_next(0);
}

int cli::run_next_hapmap_distance(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "hapmap-distance") {
        LOGGER.m(0, "Error: hapmap-distance requires a command");
        return 2;
    }
    const cli::HapmapDistanceParseResult parsed = cli::parse_hapmap_distance_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_hapmap_distance_command(parsed.command_);
    return finish_next(0);
}

int cli::run_next_mr(int argc, char* argv[]) {
    if (argc < 2 || (std::string(argv[1]) != "gsmr" && std::string(argv[1]) != "mtcojo")) {
        LOGGER.m(0, "Error: gsmr/mtcojo requires a gsmr or mtcojo command");
        return 2;
    }
    const cli::MrParseResult parsed = cli::parse_mr_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    configure_mr_reference(parsed.command_);
    if (parsed.command_.action_ == cli::MrAction::Gsmr) run_gsmr_analysis(parsed.command_.options_);
    else run_mtcojo_analysis(parsed.command_.options_);
    return finish_next(0);
}

int cli::run_next_eqtl(int argc, char* argv[]) {
    if (argc < 2 || (std::string(argv[1]) != "erm" && std::string(argv[1]) != "ecojo")) {
        LOGGER.m(0, "Error: erm/ecojo requires an erm or ecojo command");
        return 2;
    }
    const cli::EqtlParseResult parsed = cli::parse_eqtl_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    if (parsed.command_.action_ == cli::EqtlAction::Erm) run_erm_analysis(parsed.command_.erm_);
    else run_ecojo_analysis(parsed.command_.ecojo_);
    return finish_next(0);
}

void run_blup_snp_command(const cli::BlupSnpCommand& command) {
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    loader.blup_indi_file_ = command.indi_blup_file_;

    GenotypeData genotype_data(loader.autosome_num_, loader.rm_high_ld_cutoff_, loader.out_);
    read_next_genotypes(command.dosage_, loader, genotype_data);

    SNPBLUPWorkflow::Options options;
    options.operation_ = command.dosage_.dose_file_.empty() ? SNPBLUPWorkflow::Operation::HardCalls
                                                            : SNPBLUPWorkflow::Operation::Dosage;
    SNPBLUPWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}

int cli::run_next_data(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "data") {
        LOGGER.m(0, "Error: data requires a command");
        return 2;
    }
    const cli::DataParseResult parsed = cli::parse_data_command(argc - 1, argv + 1);
    if (!parsed.should_run_) {
        if (parsed.exit_code_ == 0) {
            std::cout << parsed.help_text_;
            return 0;
        }
        LOGGER.m(0, "Error: " + parsed.error_message_);
        return 2;
    }
    prepare_next_runtime(parsed.command_.runtime_.out_, parsed.command_.runtime_.threads_,
                         parsed.command_.runtime_.verbose_);
    run_data_command(parsed.command_);
    return finish_next(0);
}

void run_cojo_command(const cli::CojoCommand& command) {
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);

    // The parser validates every option value; the loader only needs the
    // autosome/chromosome interaction of the legacy validation.
    apply_next_autosome(loader);

    GenotypeData genotype_data(loader.autosome_num_, loader.rm_high_ld_cutoff_, loader.out_);
    read_bfile_genotypes(loader, genotype_data);

    // The typed command maps straight onto the workflow options; no legacy
    // argv or legacy options detour, and fields without a new-CLI option
    // keep the workflow defaults.
    COJOWorkflow::Options options;
    switch (command.action_) {
    case cli::CojoAction::Select:
    case cli::CojoAction::Joint:
        options.operation_ = COJOWorkflow::Operation::Select;
        break;
    case cli::CojoAction::Cond:
        options.operation_ = COJOWorkflow::Operation::Conditional;
        break;
    case cli::CojoAction::Sblup:
        options.operation_ = COJOWorkflow::Operation::Sblup;
        break;
    }
    options.summary_file_ = command.summary_file_;
    options.given_snplist_file_ = command.given_snplist_file_;
    options.window_size_ = command.window_kb_ * 1000;
    options.p_cutoff_ = command.p_cutoff_;
    options.collinearity_ = command.collinearity_;
    options.top_snps_ = command.top_snps_;
    options.joint_only_ = command.action_ == cli::CojoAction::Joint;
    options.genomic_control_ = command.genomic_control_;
    options.genomic_control_value_ = command.genomic_control_value_;
    options.selection_algorithm_ = command.selection_algorithm_;
    options.conditional_output_threshold_ = command.conditional_output_threshold_;
    options.sblup_lambda_ = command.sblup_lambda_;
    options.frequency_threshold_ = FREQ_THRESH;
    options.actual_genotypes_ = false;

    COJOWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}

void run_grm_command(const cli::GrmCommand& command) {
    if (command.action_ != cli::GrmAction::Build) {
        if (command.action_ == cli::GrmAction::PruneBigK && command.use_v2_module_) {
            GRM::BigKOptions options;
            options.grm_file_ = command.grm_.grm_file_;
            options.output_prefix_ = command.runtime_.out_;
            options.keep_file_ = command.grm_.keep_file_;
            options.remove_file_ = command.grm_.remove_file_;
            options.cutoff_ = command.big_k_threshold_;
            options.sparse_ = command.big_k_sparse_;
            options.has_custom_value_ = command.has_big_k_value_;
            options.custom_value_ = command.big_k_value_;
            GRM::process_big_k(options);
            return;
        }

        grm_workflow::Options workflow_options;
        workflow_options.grm_file_ = command.grm_.grm_file_;
        workflow_options.multi_grm_ = command.grm_.multi_grm_;
        workflow_options.keep_file_ = command.grm_.keep_file_;
        workflow_options.remove_file_ = command.grm_.remove_file_;
        workflow_options.input_binary_ = command.grm_.input_binary_;
        workflow_options.output_binary_ = command.output_binary_;
        workflow_options.output_prefix_ = command.runtime_.out_;

        GRM::OperationOptions operation_options;
        operation_options.grm_file_ = command.grm_.grm_file_;
        operation_options.grm_list_file_ = command.grm_.grm_file_;
        operation_options.output_prefix_ = command.runtime_.out_;
        operation_options.keep_file_ = command.grm_.keep_file_;
        operation_options.remove_file_ = command.grm_.remove_file_;
        operation_options.cutoff_ = command.grm_.cutoff_;
        operation_options.no_grm_ = command.action_ == cli::GrmAction::Singleton;
        operation_options.cutoff_detail_ = command.cutoff_detail_ || operation_options.no_grm_;

        switch (command.action_) {
        case cli::GrmAction::Build:
            return;
        case cli::GrmAction::Convert:
            grm_conversion::convert(command.grm_.grm_file_, command.grm_.input_binary_, command.runtime_.out_,
                                    command.output_binary_);
            return;
        case cli::GrmAction::Write:
            workflow_options.operation_ = grm_workflow::Operation::Write;
            workflow_options.sex_file_ = command.grm_.sex_file_;
            workflow_options.cutoff_ = command.grm_.cutoff_;
            workflow_options.adjustment_factor_ = command.grm_.adjustment_factor_;
            workflow_options.dosage_compensation_ = command.grm_.dosage_compensation_;
            grm_workflow::run(workflow_options);
            return;
        case cli::GrmAction::Merge:
            grm_merge::merge(command.grm_.grm_file_, command.grm_.input_binary_, command.runtime_.out_,
                             command.output_binary_);
            return;
        case cli::GrmAction::Align:
            grm_alignment::align(command.grm_.grm_file_, command.grm_.input_binary_);
            return;
        case cli::GrmAction::PruneBigK:
            workflow_options.operation_ = grm_workflow::Operation::PruneBigK;
            workflow_options.big_k_threshold_ = command.big_k_threshold_;
            grm_workflow::run(workflow_options);
            return;
        case cli::GrmAction::Pca:
            workflow_options.operation_ = grm_workflow::Operation::Pca;
            workflow_options.cutoff_ = command.grm_.cutoff_;
            workflow_options.pc_count_ = command.pc_count_;
            grm_workflow::run(workflow_options);
            return;
        case cli::GrmAction::Cutoff:
        case cli::GrmAction::Singleton:
            GRM::process_cutoff(operation_options);
            return;
        case cli::GrmAction::Unify:
            GRM::process_unify(operation_options);
            return;
        case cli::GrmAction::Subtract:
            GRM::process_subtract(operation_options);
            return;
        }
        return;
    }

    // The dosage sources keep the GenotypeData-backed workflow of the raw
    // --make-grm; the shared loader applies the dosage read chain.
    if (!command.dosage_.dose_file_.empty()) {
        cli::SharedLoaderOptions loader;
        apply_next_input(command.input_, command.runtime_, loader);
        GenotypeData genotype_data(loader.autosome_num_, loader.rm_high_ld_cutoff_, loader.out_);
        read_next_genotypes(command.dosage_, loader, genotype_data);

        GRMConstructionWorkflow::Options options;
        options.dominance_ = command.dominance_;
        options.xchr_ = command.xchr_;
        options.inbred_ = command.inbred_;
        options.output_binary_ = command.output_binary_;
        options.method_ = command.algorithm_;
        options.association_only_ = false;
        options.diagonal_f3_ = command.diagonal_f3_;
        options.subpopulation_file_ = command.subpopulation_file_;
        GRMConstructionWorkflow workflow(std::move(genotype_data), std::move(options));
        workflow.run();
        return;
    }

    if (command.use_v2_module_) {
        GRM::ConstructionOptions options;
        options.bfile_ = command.input_.bfile_;
        options.mbfile_ = command.input_.mbfile_;
        options.bgen_file_ = command.input_.bgen_file_;
        options.mbgen_file_ = command.input_.mbgen_file_;
        options.sample_file_ = command.input_.sample_file_;
        options.pfile_ = command.input_.pfile_;
        options.bpfile_ = command.input_.bpfile_;
        options.mpfile_ = command.input_.mpfile_;
        options.mbpfile_ = command.input_.mbpfile_;
        options.output_prefix_ = command.runtime_.out_;
        options.keep_file_ = command.input_.keep_file_;
        options.remove_file_ = command.input_.remove_file_;
        options.extract_file_ = command.input_.extract_file_;
        options.exclude_file_ = command.input_.exclude_file_;
        options.update_ref_allele_file_ = command.input_.update_ref_allele_file_;
        options.update_freq_file_ = command.input_.update_freq_file_;
        options.update_sex_file_ = command.input_.update_sex_file_;
        options.chromosome_ = command.input_.chr_;
        options.autosome_ = command.input_.autosome_;
        options.autosome_num_ = command.input_.autosome_num_;
        options.maf_ = command.input_.maf_;
        options.max_maf_ = command.input_.max_maf_ > 0.0 ? command.input_.max_maf_ : 0.5;
        options.geno_rate_ = command.geno_rate_;
        options.info_score_ = command.info_score_;
        options.dosage_compensation_ = command.dos_dc_;
        options.hard_call_thresh_ = command.hard_call_thresh_;
        options.dosage_call_ = command.dosage_call_;
        options.algorithm_ = command.algorithm_;
        options.num_parts_ = command.num_parts_;
        options.part_ = command.part_;
        options.dominance_ = command.dominance_;
        options.xchr_ = command.xchr_;
        options.sparse_ = command.sparse_output_;
        options.sparse_cutoff_ = command.sparse_cutoff_;
        options.dosage_compensation_ = command.xchr_dosage_compensation_;
        GRM::process_construction(options);
        return;
    }

    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    loader.rm_high_ld_cutoff_ = command.rm_high_ld_;

    // The parser validates every option value; the loader only needs the
    // autosome/chromosome interaction of the legacy validation. The
    // X-chromosome selection overrides any autosome span like the legacy
    // validation does.
    apply_next_autosome(loader);
    if (command.xchr_) loader.extract_chr_start_ = loader.extract_chr_end_ = loader.autosome_num_ + 1;

    GenotypeData genotype_data(loader.autosome_num_, loader.rm_high_ld_cutoff_, loader.out_);
    read_bfile_genotypes(loader, genotype_data);

    // The typed command maps straight onto the workflow options; no legacy
    // argv or legacy options detour, and fields without a new-CLI option
    // keep the workflow defaults.
    GRMConstructionWorkflow::Options options;
    options.dominance_ = command.dominance_;
    options.xchr_ = command.xchr_;
    options.inbred_ = command.inbred_;
    options.output_binary_ = command.output_binary_;
    options.method_ = command.algorithm_;
    options.association_only_ = false;
    options.diagonal_f3_ = command.diagonal_f3_;
    options.subpopulation_file_ = command.subpopulation_file_;

    GRMConstructionWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}

void run_reml_command(const cli::RemlCommand& command) {
    // The typed command maps straight onto the workflow options; no legacy
    // argv, no legacy options detour, and fields without a new-CLI option
    // keep the workflow defaults.
    if (command.action_ == cli::RemlAction::Bivariate) {
        run_bivariate_reml_command(command);
        return;
    }
    // The univariate mapping runs univariate_reml_workflow directly
    // (association_only_ stays false because the MLMA triggers are not part
    // of the new command).
    univariate_reml_workflow::Options options;
    options.grm_file_ = command.grm_.grm_file_;
    options.multi_grm_ = command.grm_.multi_grm_;
    options.input_binary_ = command.grm_.input_binary_;
    options.phenotype_file_ = command.pheno_.phenotype_file_;
    options.selected_trait_ = command.pheno_.selected_trait_;
    options.quantitative_covariate_file_ = command.pheno_.quantitative_covariate_file_;
    options.covariate_file_ = command.pheno_.covariate_file_;
    options.quantitative_environment_file_ = command.quantitative_environment_file_;
    options.environment_file_ = command.environment_file_;
    options.keep_file_ = command.grm_.keep_file_;
    options.remove_file_ = command.grm_.remove_file_;
    options.sex_file_ = command.grm_.sex_file_;
    options.weight_file_ = command.weight_file_;
    options.cutoff_ = command.grm_.cutoff_;
    options.adjustment_factor_ = command.grm_.adjustment_factor_;
    options.dosage_compensation_ = command.grm_.dosage_compensation_;
    options.predict_random_effects_ = command.solver_.predict_random_effects_;
    options.estimate_fixed_effects_ = command.solver_.estimate_fixed_effects_;
    options.estimate_fixed_effect_variance_ = command.solver_.estimate_fixed_effect_variance_;
    options.reml_method_ = command.solver_.algorithm_;
    options.max_iterations_ = command.solver_.max_iterations_;
    options.inversion_.method_ = command.solver_.inversion_method_;
    options.inversion_.diagonal_adjustment_ = command.solver_.diagonal_adjustment_;
    options.inversion_.diagonal_multiplier_ = command.solver_.diagonal_multiplier_;
    options.prior_proportions_ = command.solver_.prior_proportions_;
    options.prior_variances_ = command.solver_.prior_variances_;
    options.reduced_component_drop_ = command.solver_.reduced_component_drop_;
    options.no_likelihood_ratio_test_ = command.solver_.no_likelihood_ratio_test_;
    options.prevalence_ = command.prevalence_;
    options.no_constraint_ = command.solver_.no_constraint_;
    options.within_family_ = command.solver_.within_family_;
    options.bending_ = command.solver_.bending_;
    options.unit_diagonal_ = command.solver_.unit_diagonal_;
    options.fixed_variance_ = command.solver_.fixed_variance_;
    options.force_converge_ = command.solver_.force_converge_;
    options.no_converge_ = command.solver_.no_converge_;
    options.allow_constrained_run_ = command.solver_.allow_constrained_run_;
    options.cross_validation_ = command.solver_.cross_validation_;
    options.output_prefix_ = command.runtime_.out_;
    univariate_reml_workflow::run(options);
}

void run_he_command(const cli::HeCommand& command) {
    // The typed command maps straight onto the he_analysis options; no legacy
    // argv, no legacy options detour. The mapping mirrors the legacy
    // --HEreg/--HEreg-bivar dispatch field for field: the HE regressions read
    // their binary GRM streams themselves, keep/remove are the only sample
    // filters, and the univariate action analyses trait 1.
    he_analysis::Options options;
    options.grm_file_ = command.grm_.grm_file_;
    options.multi_grm_ = command.grm_.multi_grm_;
    options.phenotype_file_ = command.pheno_.phenotype_file_;
    options.keep_file_ = command.grm_.keep_file_;
    options.remove_file_ = command.grm_.remove_file_;
    options.selected_trait_ = command.pheno_.selected_trait_;
    options.second_trait_ = command.second_trait_;
    options.output_prefix_ = command.runtime_.out_;
    if (command.action_ == cli::HeAction::Bivariate) he_analysis::run_bivariate(options);
    else he_analysis::run_univariate(options);
}

void run_mlma_command(const cli::MlmaCommand& command) {
    // The typed command maps straight onto the workflow options; no legacy
    // argv, no legacy options detour, and fields without a new-CLI option
    // keep the workflow defaults. The PLINK genotypes are required: the
    // shared loader applies the keep/remove/marker filters, and the workflow
    // constructs the GRM from them when no GRM input is given.
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);

    // The parser validates every option value; the loader only needs the
    // autosome/chromosome interaction of the legacy validation.
    apply_next_autosome(loader);

    GenotypeData genotype_data(loader.autosome_num_, loader.rm_high_ld_cutoff_, loader.out_);
    if (!command.dosage_.dose_file_.empty()) {
        // The raw --mlma dispatch accepted the dosage sources, but the
        // per-marker association tests read the hard-call genotype matrix
        // that dosage files do not provide (the pinned reference crashed
        // there). Report it instead of crashing.
        LOGGER.e(0, "the MLM association test needs hard-call genotypes; dosage input does not support it.");
    }
    read_bfile_genotypes(loader, genotype_data);

    // The mapping mirrors the legacy mlma_options() field for field, with the
    // subtraction pair, the internal-GRM construction mode and the covariate
    // pre-adjustment switch coming from the MLMA slice.
    MLMAWorkflow::Options options;
    options.grm_file_ = command.grm_.grm_file_;
    options.multi_grm_ = command.grm_.multi_grm_;
    options.subtract_grm_file_ = command.subtract_grm_file_;
    options.input_binary_ = command.grm_.input_binary_;
    options.phenotype_file_ = command.pheno_.phenotype_file_;
    options.quantitative_covariate_file_ = command.pheno_.quantitative_covariate_file_;
    options.covariate_file_ = command.pheno_.covariate_file_;
    options.selected_trait_ = command.pheno_.selected_trait_;
    options.max_iterations_ = command.solver_.max_iterations_;
    options.prior_proportions_ = command.solver_.prior_proportions_;
    options.prior_variances_ = command.solver_.prior_variances_;
    options.no_constraint_ = command.solver_.no_constraint_;
    options.within_family_ = command.solver_.within_family_;
    options.inbred_ = command.inbred_;
    options.no_adjust_covariates_ = command.no_adjust_covariates_;
    options.reml_method_ = command.solver_.algorithm_;
    options.inversion_.method_ = command.solver_.inversion_method_;
    options.inversion_.diagonal_adjustment_ = command.solver_.diagonal_adjustment_;
    options.inversion_.diagonal_multiplier_ = command.solver_.diagonal_multiplier_;
    options.fixed_variance_ = command.solver_.fixed_variance_;
    options.force_converge_ = command.solver_.force_converge_;
    options.no_converge_ = command.solver_.no_converge_;
    options.allow_constrained_run_ = command.solver_.allow_constrained_run_;

    MLMAWorkflow workflow(std::move(genotype_data), std::move(options));
    if (command.action_ == cli::MlmaAction::Loco) workflow.run_loco();
    else workflow.run();
}

void run_fastgwa_command(const cli::FastGwaCommand& command) {
    FastFAM::Options options;
    switch (command.action_) {
    case cli::FastGwaAction::Lr:
        options.mode_ = FastFAM::Mode::LR;
        break;
    case cli::FastGwaAction::Mlm:
        options.mode_ = FastFAM::Mode::Grammar;
        break;
    case cli::FastGwaAction::Exact:
        options.mode_ = FastFAM::Mode::Exact;
        break;
    case cli::FastGwaAction::Binary:
        options.mode_ = FastFAM::Mode::Binary;
        break;
    case cli::FastGwaAction::LoadModel:
        options.mode_ = FastFAM::Mode::LoadModel;
        break;
    }
    options.out_prefix_ = command.runtime_.out_ + ".fastGWA";

    const cli::GenotypeInputOptions& input = command.input_;
    const cli::FastGwaGenotypeOptions& genotype = command.genotype_;
    options.pheno_input_.keep_file_ = input.keep_file_;
    options.pheno_input_.remove_file_ = input.remove_file_;
    options.pheno_input_.external_pheno_file_ = command.pheno_.phenotype_file_;
    options.pheno_input_.trait_column_ = command.pheno_.selected_trait_;
    options.pheno_input_.sex_file_ = input.update_sex_file_;
    options.marker_input_.extract_file_ = input.extract_file_;
    options.marker_input_.exclude_file_ = input.exclude_file_;
    options.marker_input_.update_ref_allele_file_ = input.update_ref_allele_file_;
    options.marker_input_.last_chr_autosome_ = input.autosome_num_;
    options.marker_input_.end_chr_ = input.autosome_num_ + 4;
    if (input.chr_ != 0) {
        options.marker_input_.start_chr_ = input.chr_;
        options.marker_input_.end_chr_ = input.chr_;
    } else if (input.autosome_) {
        options.marker_input_.start_chr_ = 1;
        options.marker_input_.end_chr_ = input.autosome_num_;
    }
    options.geno_input_.update_freq_file_ = input.update_freq_file_;
    options.geno_input_.min_maf_ = input.maf_;
    options.geno_input_.max_maf_ = input.max_maf_;
    options.geno_input_.geno_rate_ = genotype.geno_;
    options.geno_input_.info_score_ = genotype.info_;
    options.geno_input_.dos_dc_ = genotype.dc_;
    options.geno_input_.hard_call_thresh_ = genotype.hard_call_thresh_;
    options.geno_input_.dosage_call_ = genotype.dosage_call_;

    if (!input.bfile_.empty()) {
        options.pheno_input_.fam_file_ = input.bfile_ + ".fam";
        options.marker_input_.bim_file_ = input.bfile_ + ".bim";
        options.geno_input_.bed_file_ = input.bfile_ + ".bed";
    } else if (!input.mbfile_.empty()) {
        options.pheno_input_.multi_fam_file_ = expand_fastgwa_file_list("--mbfile", input.mbfile_, ".fam");
        options.marker_input_.multi_bim_file_ = expand_fastgwa_file_list("--mbfile", input.mbfile_, ".bim");
        options.geno_input_.multi_bed_file_ = expand_fastgwa_file_list("--mbfile", input.mbfile_, ".bed");
    } else if (!genotype.bgen_file_.empty()) {
        options.pheno_input_.sample_file_ = genotype.sample_file_;
        options.marker_input_.bgen_file_ = genotype.bgen_file_;
        options.geno_input_.bgen_file_ = genotype.bgen_file_;
    } else if (!genotype.mbgen_file_.empty()) {
        const std::string files = expand_fastgwa_file_list("--mbgen", genotype.mbgen_file_, ".bgen");
        options.pheno_input_.sample_file_ = genotype.sample_file_;
        options.marker_input_.multi_bgen_file_ = files;
        options.geno_input_.multi_bgen_file_ = files;
    } else if (!genotype.pfile_.empty()) {
        options.pheno_input_.psam_file_ = genotype.pfile_ + ".psam";
        options.marker_input_.pvar_file_ = genotype.pfile_ + ".pvar";
        options.geno_input_.pgen_file_ = genotype.pfile_ + ".pgen";
    } else if (!genotype.bpfile_.empty()) {
        options.pheno_input_.fam_file_ = genotype.bpfile_ + ".fam";
        options.marker_input_.bim_file_ = genotype.bpfile_ + ".bim";
        options.geno_input_.pgen_file_ = genotype.bpfile_ + ".pgen";
    } else if (!genotype.mpfile_.empty()) {
        options.pheno_input_.multi_psam_file_ = expand_fastgwa_file_list("--mpfile", genotype.mpfile_, ".psam");
        options.marker_input_.multi_pvar_file_ = expand_fastgwa_file_list("--mpfile", genotype.mpfile_, ".pvar");
        options.geno_input_.multi_pgen_file_ = expand_fastgwa_file_list("--mpfile", genotype.mpfile_, ".pgen");
    } else if (!genotype.mbpfile_.empty()) {
        options.pheno_input_.multi_fam_file_ = expand_fastgwa_file_list("--mbpfile", genotype.mbpfile_, ".fam");
        options.marker_input_.multi_bim_file_ = expand_fastgwa_file_list("--mbpfile", genotype.mbpfile_, ".bim");
        options.geno_input_.multi_pgen_file_ = expand_fastgwa_file_list("--mbpfile", genotype.mbpfile_, ".pgen");
    } else {
        LOGGER.e(0, "fastGWA requires one genotype input.");
    }

    options.covar_input_.qcovar_file_ = command.pheno_.quantitative_covariate_file_;
    options.covar_input_.covar_file_ = command.pheno_.covariate_file_;
    options.covar_input_.rcovar_file_ = command.covar_.rcovar_file_;
    options.covar_input_.envir_file_ = command.covar_.envir_file_;
    options.covar_input_.max_level_ = command.covar_.covar_maxlevel_;
    options.covar_input_.test_covar_file_ = command.covar_.test_covar_file_;
    options.envir_ = !command.covar_.envir_file_.empty();

    const cli::FastGwaModifierOptions& modifiers = command.modifiers_;
    options.grm_sparse_prefix_ = modifiers.grm_sparse_file_;
    options.load_model_prefix_ = command.model_prefix_;
    options.load_inv_prefix_ = modifiers.load_inv_file_;
    switch (modifiers.inverse_) {
    case cli::FastGwaInverseMethod::Ldlt:
        options.inverse_method_ = "ldlt";
        break;
    case cli::FastGwaInverseMethod::Llt:
        options.inverse_method_ = "llt";
        break;
    case cli::FastGwaInverseMethod::Cg:
        options.inverse_method_ = "cg";
        break;
    case cli::FastGwaInverseMethod::Pardiso:
        options.inverse_method_ = "pardiso";
        break;
    case cli::FastGwaInverseMethod::Tcg:
        options.inverse_method_ = "tcg";
        break;
    case cli::FastGwaInverseMethod::Lscg:
        options.inverse_method_ = "lscg";
        break;
    case cli::FastGwaInverseMethod::InvT1:
        options.inverse_method_ = "inv-t1";
        break;
    }
    switch (modifiers.est_vg_) {
    case cli::FastGwaVgEstimator::Reml:
        options.vg_estimator_ = "REML";
        break;
    case cli::FastGwaVgEstimator::He:
        options.vg_estimator_ = "HE";
        break;
    case cli::FastGwaVgEstimator::Mcreml:
        options.vg_estimator_ = "MCREML";
        break;
    }
    options.has_fixed_ge_ = !modifiers.ge_.empty();
    if (options.has_fixed_ge_) {
        options.fixed_genetic_variance_ = modifiers.ge_.at(0);
        options.fixed_residual_variance_ = modifiers.ge_.at(1);
    }
    options.model_only_ = modifiers.model_only_;
    options.burden_test_ = command.burden_test_;
    options.set_list_ = command.set_list_file_;
    options.save_inverse_ = modifiers.save_inv_;
    options.save_residual_ = modifiers.save_residual_;
    options.save_binary_ = modifiers.save_bin_;
    options.no_filter_ = genotype.no_filter_ || genotype.implicit_no_filter_;
    options.save_pheno_ = modifiers.save_pheno_;
    options.joint_covar_ = modifiers.joint_covar_;
    options.force_gwa_ = modifiers.force_gwa_;
    options.reml_detail_ = modifiers.reml_detail_;
    options.h2_limit_ = modifiers.h2_limit_;
    options.seed_ = modifiers.seed_;
    options.rel_only_ = modifiers.rel_only_;
    options.cv_threshold_ = modifiers.cv_threshold_;
    options.tao_start_ = modifiers.tao_start_;
    options.optimal_rho_ = modifiers.optimal_rho_;
    options.no_sandwich_ = modifiers.no_sandwich_;
    options.grid_size_ = static_cast<double>(modifiers.grid_size_);
    options.c_inf_ = modifiers.c_inf_;
    options.c_inf_no_filter_ = modifiers.c_inf_no_filter_;

    if (!options.covar_input_.test_covar_file_.empty()) {
        Covar::test_covar(options.covar_input_);
    }
    FastFAM::process_main(options);
}

void run_ld_command(const cli::LdCommand& command) {
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    if (command.action_ == cli::LdAction::Blocks) {
        loader.ld_ = true;
        loader.ld_file_ = command.snplist_file_;
    }

    GenotypeData genotype_data(loader.autosome_num_, loader.rm_high_ld_cutoff_, loader.out_);
    if (command.action_ != cli::LdAction::ScoreRegion || command.score_file_.empty()) {
        read_next_genotypes(command.dosage_, loader, genotype_data);
    }

    LDWorkflow::Options options;
    switch (command.action_) {
    case cli::LdAction::Matrix:
        LOGGER.e(0, "LD matrix must use the parameterized v2 process_main.");
        break;
    case cli::LdAction::Blocks:
        options.operation_ = LDWorkflow::Operation::Blocks;
        break;
    case cli::LdAction::Prune:
        options.operation_ = LDWorkflow::Operation::Prune;
        break;
    case cli::LdAction::Score:
        options.operation_ = LDWorkflow::Operation::MeanRsq;
        break;
    case cli::LdAction::ScoreMulti:
        options.operation_ = LDWorkflow::Operation::MultiSet;
        break;
    case cli::LdAction::ScoreRegion:
        options.operation_ = LDWorkflow::Operation::Region;
        break;
    case cli::LdAction::MaxRsq:
        options.operation_ = LDWorkflow::Operation::MaxRsq;
        break;
    }
    options.window_size_ = command.window_kb_ * 1000.0;
    options.alpha_ = command.alpha_;
    options.include_q_ = command.include_q_;
    options.rsq_cutoff_ = command.rsq_cutoff_;
    options.dominance_ = command.dominance_;
    options.multi_set_file_ = command.set_list_file_;
    options.region_file_ = command.score_file_;
    options.segment_size_ = command.segment_kb_ * 1000;
    options.pruning_cutoff_ = command.prune_rsq_;
    options.adjust_ld_score_ = command.adjust_;
    LDWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}

void run_simulation_command(const cli::SimulationCommand& command) {
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    GenotypeData genotype_data(loader.autosome_num_, loader.rm_high_ld_cutoff_, loader.out_);
    apply_next_autosome(loader);
    if (!command.dosage_.dose_file_.empty()) {
        // The raw simulation dispatch read the dosage sources through the
        // shared data slice; --autosome is inactive for dosage data there.
        read_next_genotypes(command.dosage_, loader, genotype_data);
    } else {
        read_bfile_genotypes(loader, genotype_data);
    }

    GWASSimulationWorkflow::Options options;
    options.replicates_ = command.replicates_;
    options.qtl_file_ = command.causal_file_;
    options.case_count_ = command.case_count_;
    options.control_count_ = command.control_count_;
    options.heritability_ = command.heritability_;
    options.prevalence_ = command.prevalence_;
    // The random default seed stays a SimulationCommand decision: the same
    // time-derived negative seed the legacy invocation slice carried.
    loader.simu_seed_ = command.seed_set_ ? static_cast<double>(command.seed_) : -random_normal::rand_seed();
    options.seed_ = static_cast<int>(loader.simu_seed_);
    options.output_causal_ = command.output_causal_;
    options.em_bayes_b_ = command.em_bayes_b_;
    options.effect_model_ = command.effect_model_;
    GWASSimulationWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}

void run_hapmap_distance_command(const cli::HapmapDistanceCommand& command) {
    std::vector<genetic_distance::Marker> markers =
        genetic_distance::read_plink_bim(command.input_.bfile_ + ".bim");
    genetic_distance::write_hap_map(command.map_prefix_, command.input_.autosome_num_, markers,
                                    command.runtime_.out_);
}

void run_data_command(const cli::DataCommand& command) {
    if (command.action_ == cli::DataAction::TestCovar) {
        // The standalone covariate diagnostic: the raw --test-covar spelling
        // ran entirely inside the Covar module, independent of any genotype
        // or phenotype state; the matrices are only printed, never modified.
        Covar::Options options;
        options.test_covar_file_ = command.test_covar_.template_file_;
        options.qcovar_file_ = command.test_covar_.qcovar_file_;
        options.covar_file_ = command.test_covar_.covar_file_;
        options.rcovar_file_ = command.test_covar_.rcovar_file_;
        options.envir_file_ = command.test_covar_.envir_file_;
        options.max_level_ = command.test_covar_.max_level_;
        Covar::test_covar(options);
        return;
    }

    if (command.action_ == cli::DataAction::RawIllumina) {
        raw_illumina::convert(command.raw_summary_file_, command.raw_file_list_, command.gencall_,
                              command.runtime_.out_);
        return;
    }

    const bool v2_action = command.action_ == cli::DataAction::Frequency ||
                           command.action_ == cli::DataAction::FrequencyX ||
                           command.action_ == cli::DataAction::RecodeTransposed ||
                           command.action_ == cli::DataAction::SumGenoX;
    const bool v2_make_bed = command.action_ == cli::DataAction::MakeBed &&
                             command.dosage_.dose_file_.empty() &&
                             !has_legacy_region_filter(command.region_);
    // BGEN/PGEN input has no GenotypeData path; make-bed with a single BGEN
    // file (with or without region filters) runs through the v2 converter
    // exactly like the raw --bgen --make-bed invocation.
    const bool bgen_make_bed = command.action_ == cli::DataAction::MakeBed &&
                               command.input_.has_bgen_input();
    if (v2_action || v2_make_bed || bgen_make_bed) {
        Geno::process_data(geno_data_options(command));
        return;
    }

    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    apply_next_regions(command.region_, loader);
    GenotypeData genotype_data(loader.autosome_num_, loader.rm_high_ld_cutoff_, loader.out_);
    read_next_genotypes(command.dosage_, loader, genotype_data);

    if (command.action_ == cli::DataAction::MakeBed) {
        genotype_data.save_plink();
        return;
    }
    if (command.action_ == cli::DataAction::FrequencyV1) {
        genotype_data.save_freq(false);
        return;
    }
    if (command.action_ == cli::DataAction::Recode) {
        genotype_data.save_x_mat(command.recode_method_ == cli::DataRecodeMethod::Nomiss,
                                 command.recode_method_ == cli::DataRecodeMethod::Std);
        return;
    }
    LOGGER.e(0, "invalid legacy data operation");
}
