#include "analysis/cojo/COJOWorkflow.h"
#include "analysis/fastbat/MBATWorkflow.h"
#include "analysis/fastbat/SBATWorkflow.h"
#include "analysis/fastbat/acat.hpp"
#include "analysis/fastgwa/FastFAM.h"
#include "analysis/mlma/MLMAWorkflow.h"

#include "cli/BatCli.h"
#include "cli/CliRuntime.h"
#include "cli/CojoCli.h"
#include "cli/FastGwaCli.h"
#include "cli/MlmaCli.h"
#include "cli/SharedLoaderOptions.h"
#include "cli/TypedRunners.h"

#include "data/individual/GenotypeData.h"

#include "infra/Logger.h"
#include "infra/file_utils.h"

#include "linalg/ExecutionContext.hpp"

#include <cmath>
#include <iostream>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

std::string expand_fastgwa_file_list(const std::string& flag, const std::string& list_file,
                                     const std::string& suffix) {
    std::map<std::string, std::vector<std::string>> input{{flag, {list_file}}};
    std::map<std::string, std::string> expanded;
    add_m_file_lists_option("files", suffix, flag, input, expanded);
    return expanded.at("files");
}

gcta_linalg::BackendKind parse_backend(const std::string& device) {
    if (device == "cuda") return gcta_linalg::BackendKind::Cuda;
    if (device == "metal") return gcta_linalg::BackendKind::Metal;
    return gcta_linalg::BackendKind::Cpu;
}

gcta_linalg::ExecutionContext association_execution_context(const cli::MlmaCommand& command) {
    gcta_linalg::ExecutionContext context;
    context.backend = parse_backend(command.device_);
    context.device_id = command.gpu_id_;
    // Rejecting the device here keeps the runner ahead of its genotype read:
    // a rejected device leaves only the log behind.
    gcta_linalg::require_backend(context);
    return context;
}

} // namespace

int cli::run_next_cojo(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "cojo") {
        LOGGER.m(0, "Error: cojo requires a command: "
                    "gcta cojo select|joint [options] | gcta cojo cond <snplist> "
                    "[options] | gcta cojo sblup <lambda> [options]");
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
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_cojo_command(parsed.command_);
    return 0;
}

void run_cojo_command(const cli::CojoCommand& command) {
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    apply_next_regions(command.region_, loader);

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
    options.frequency_threshold_ = command.frequency_threshold_;
    options.actual_genotypes_ = false;

    COJOWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}

int cli::run_next_mlma(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "mlma") {
        LOGGER.m(0, "Error: mlma requires a command: "
                    "gcta mlma model [options] | gcta mlma loco [options]");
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
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_mlma_command(parsed.command_);
    return 0;
}

void run_mlma_command(const cli::MlmaCommand& command) {
    // The typed command maps straight onto the workflow options; no legacy
    // argv, no legacy options detour, and fields without a new-CLI option
    // keep the workflow defaults. The PLINK genotypes are required: the
    // shared loader applies the keep/remove/marker filters, and the workflow
    // constructs the GRM from them when no GRM input is given.
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    apply_next_regions(command.region_, loader);

    // The parser validates every option value; the loader only needs the
    // autosome/chromosome interaction of the legacy validation.
    apply_next_autosome(loader);

    // The association-scan backend is fixed before any data is read, so an
    // unusable device fails with the log only, like the other GPU commands.
    const gcta_linalg::ExecutionContext association_context = association_execution_context(command);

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
    options.association_context_ = association_context;

    MLMAWorkflow workflow(std::move(genotype_data), std::move(options));
    if (command.action_ == cli::MlmaAction::Loco) workflow.run_loco();
    else workflow.run();
}

int cli::run_next_fastgwa(int argc, char* argv[]) {
    if (argc < 2 || std::string(argv[1]) != "fastgwa") {
        LOGGER.m(0, "Error: fastgwa requires a command: "
                    "gcta fastgwa lr|mlm|exact|binary [options] | "
                    "gcta fastgwa load-model <model-prefix> [options]");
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

    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_fastgwa_command(parsed.command_);
    return 0;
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

    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_bat_command(parsed.command_);
    return 0;
}

void run_bat_command(const cli::BatCommand& command) {
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    apply_next_regions(command.region_, loader);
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
        options.frequency_threshold_ = command.frequency_threshold_;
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
    options.frequency_threshold_ = command.frequency_threshold_;
    MBATWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}
