#include "analysis/grm/GRM.h"
#include "analysis/grm/GRMAlignment.h"
#include "analysis/grm/GRMConstructionWorkflow.h"
#include "analysis/grm/GRMConversion.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/grm/GRMWorkflow.h"
#include "analysis/ld/LD.h"
#include "analysis/ld/LDWorkflow.h"
#include "analysis/pca/PCAdjustWorkflow.h"
#include "analysis/pca/PCProjectWorkflow.h"
#include "analysis/population/GeneticDistance.h"
#include "analysis/population/PopulationWorkflow.h"

#include "cli/CliRuntime.h"
#include "cli/GrmCli.h"
#include "cli/LdCli.h"
#include "cli/PopulationCli.h"
#include "cli/SharedLoaderOptions.h"
#include "cli/TypedRunners.h"

#include "data/individual/GenotypeData.h"

#include "infra/Logger.h"

#include "linalg/ExecutionContext.hpp"

#include <iostream>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

gcta_linalg::BackendKind parse_backend(const std::string& device) {
    if (device == "cuda") return gcta_linalg::BackendKind::Cuda;
    if (device == "metal") return gcta_linalg::BackendKind::Metal;
    return gcta_linalg::BackendKind::Cpu;
}

gcta_linalg::ExecutionContext grm_execution_context(const cli::GrmCommand& command) {
    gcta_linalg::ExecutionContext context;
    context.backend = parse_backend(command.device_);
    context.device_id = command.gpu_id_;
    // Rejecting the device here keeps every runner ahead of its output files:
    // a rejection inside the construction left a .grm.id without a GRM.
    gcta_linalg::require_backend(context);
    return context;
}

grm_workflow::Options make_workflow_options(const cli::GrmCommand& command) {
    grm_workflow::Options options;
    options.grm_file_ = command.grm_.grm_file_;
    options.multi_grm_ = command.grm_.multi_grm_;
    options.keep_file_ = command.grm_.keep_file_;
    options.remove_file_ = command.grm_.remove_file_;
    options.input_binary_ = command.grm_.input_binary_;
    options.output_binary_ = command.output_binary_;
    options.output_prefix_ = command.runtime_.out_;
    return options;
}

GRM::OperationOptions make_operation_options(const cli::GrmCommand& command) {
    GRM::OperationOptions options;
    options.grm_file_ = command.grm_.grm_file_;
    options.grm_list_file_ = command.grm_.grm_file_;
    options.output_prefix_ = command.runtime_.out_;
    options.keep_file_ = command.grm_.keep_file_;
    options.remove_file_ = command.grm_.remove_file_;
    options.cutoff_ = command.grm_.cutoff_;
    options.no_grm_ = command.action_ == cli::GrmAction::Singleton;
    options.cutoff_detail_ = command.cutoff_detail_ || options.no_grm_;
    return options;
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
    options.execution_context_.backend = parse_backend(command.device_);
    options.execution_context_.device_id = command.gpu_id_;
    try {
        // LD truncates <out>.zld in its constructor, so the device is checked first.
        gcta_linalg::require_backend(options.execution_context_);
        LD::process_main(options);
    } catch (const std::exception& error) {
        LOGGER.e(0, error.what());
    }
}

} // namespace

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
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_grm_command(parsed.command_);
    return 0;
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

        switch (command.action_) {
        case cli::GrmAction::Build:
            return;
        case cli::GrmAction::Convert:
            grm_conversion::convert(command.grm_.grm_file_, command.grm_.input_binary_, command.runtime_.out_,
                                    command.output_binary_);
            return;
        case cli::GrmAction::Write: {
            grm_workflow::Options workflow_options = make_workflow_options(command);
            workflow_options.operation_ = grm_workflow::Operation::Write;
            workflow_options.sex_file_ = command.grm_.sex_file_;
            workflow_options.cutoff_ = command.grm_.cutoff_;
            workflow_options.adjustment_factor_ = command.grm_.adjustment_factor_;
            workflow_options.dosage_compensation_ = command.grm_.dosage_compensation_;
            grm_workflow::run(workflow_options);
            return;
        }
        case cli::GrmAction::Merge:
            grm_merge::merge(command.grm_.grm_file_, command.grm_.input_binary_, command.runtime_.out_,
                             command.output_binary_);
            return;
        case cli::GrmAction::Align:
            grm_alignment::align(command.grm_.grm_file_, command.grm_.input_binary_);
            return;
        case cli::GrmAction::PruneBigK: {
            grm_workflow::Options workflow_options = make_workflow_options(command);
            workflow_options.operation_ = grm_workflow::Operation::PruneBigK;
            workflow_options.big_k_threshold_ = command.big_k_threshold_;
            grm_workflow::run(workflow_options);
            return;
        }
        case cli::GrmAction::Pca: {
            grm_workflow::Options workflow_options = make_workflow_options(command);
            workflow_options.operation_ = grm_workflow::Operation::Pca;
            workflow_options.cutoff_ = command.grm_.cutoff_;
            workflow_options.pc_count_ = command.pc_count_;
            workflow_options.execution_context_ = grm_execution_context(command);
            try {
                grm_workflow::run(workflow_options);
            } catch (const std::exception& error) {
                LOGGER.e(0, error.what());
            }
            return;
        }
        case cli::GrmAction::Cutoff:
        case cli::GrmAction::Singleton:
            GRM::process_cutoff(make_operation_options(command));
            return;
        case cli::GrmAction::Unify:
            GRM::process_unify(make_operation_options(command));
            return;
        case cli::GrmAction::Subtract:
            GRM::process_subtract(make_operation_options(command));
            return;
        }
        return;
    }

    // The dosage sources keep the GenotypeData-backed workflow of the raw
    // --make-grm; the shared loader applies the dosage read chain.
    if (!command.dosage_.dose_file_.empty()) {
        cli::SharedLoaderOptions loader;
        apply_next_input(command.input_, command.runtime_, loader);
        apply_next_regions(command.region_, loader);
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
        options.execution_context_ = grm_execution_context(command);
        try {
            GRMConstructionWorkflow workflow(std::move(genotype_data), std::move(options));
            workflow.run();
        } catch (const std::exception& error) {
            LOGGER.e(0, error.what());
        }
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
        options.execution_context_ = grm_execution_context(command);
        try {
            GRM::process_construction(options);
        } catch (const std::exception& error) {
            LOGGER.e(0, error.what());
        }
        return;
    }

    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    apply_next_regions(command.region_, loader);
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
    options.execution_context_ = grm_execution_context(command);

    try {
        GRMConstructionWorkflow workflow(std::move(genotype_data), std::move(options));
        workflow.run();
    } catch (const std::exception& error) {
        LOGGER.e(0, error.what());
    }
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
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    if (parsed.command_.action_ == cli::LdAction::Matrix) run_ld_matrix_command(parsed.command_);
    else run_ld_command(parsed.command_);
    return 0;
}

void run_ld_command(const cli::LdCommand& command) {
    gcta_linalg::ExecutionContext execution_context;
    execution_context.backend = parse_backend(command.device_);
    execution_context.device_id = command.gpu_id_;
    try {
        // Reject an unusable device before loading genotypes or opening outputs.
        gcta_linalg::require_backend(execution_context);
    } catch (const std::exception& error) {
        LOGGER.e(0, error.what());
    }

    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    apply_next_regions(command.region_, loader);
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
        LOGGER.e(0, "LD matrix must use the dedicated LD matrix runner.");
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
    options.execution_context_ = execution_context;
    try {
        LDWorkflow workflow(std::move(genotype_data), std::move(options));
        workflow.run();
    } catch (const std::exception& error) {
        LOGGER.e(0, error.what());
    }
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

    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_population_command(parsed.command_);
    return 0;
}

void run_population_command(const cli::PopulationCommand& command) {
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    apply_next_regions(command.region_, loader);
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
        options.frequency_threshold_ = cli::FREQ_THRESH;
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
