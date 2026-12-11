#include "analysis/eqtl/ECOJO.h"
#include "analysis/eqtl/ERM.h"
#include "analysis/mendelian_randomization/GSMR.h"
#include "analysis/mendelian_randomization/MTCOJO.h"
#include "analysis/population/GeneticDistance.h"
#include "analysis/simulation/GWASSimulationWorkflow.h"

#include "cli/CliRuntime.h"
#include "cli/DataCli.h"
#include "cli/EqtlCli.h"
#include "cli/HapmapDistanceCli.h"
#include "cli/MrCli.h"
#include "cli/SharedLoaderOptions.h"
#include "cli/SimulationCli.h"
#include "cli/TypedRunners.h"

#include "data/individual/Covar.h"
#include "data/individual/GenotypeData.h"
#include "data/individual/formats/RawIllumina.h"

#include "infra/Logger.h"
#include "infra/random_normal.h"

#include <iostream>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {

void configure_mr_reference(const cli::MrCommand& command) {
    configure_reference_input(command.input_, command.maf_given_ ? command.input_.maf_ : 0.0,
                              command.max_maf_given_ ? command.input_.max_maf_ : 0.5);
}

} // namespace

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
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    configure_mr_reference(parsed.command_);
    if (parsed.command_.action_ == cli::MrAction::Gsmr) run_gsmr_analysis(parsed.command_.options_);
    else run_mtcojo_analysis(parsed.command_.options_);
    return 0;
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
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    if (parsed.command_.action_ == cli::EqtlAction::Erm) run_erm_analysis(parsed.command_.erm_);
    else run_ecojo_analysis(parsed.command_.ecojo_);
    return 0;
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
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_simulation_command(parsed.command_);
    return 0;
}

void run_simulation_command(const cli::SimulationCommand& command) {
    cli::SharedLoaderOptions loader;
    apply_next_input(command.input_, command.runtime_, loader);
    apply_next_regions(command.region_, loader);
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
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_hapmap_distance_command(parsed.command_);
    return 0;
}

void run_hapmap_distance_command(const cli::HapmapDistanceCommand& command) {
    std::vector<genetic_distance::Marker> markers =
        genetic_distance::read_plink_bim(command.input_.bfile_ + ".bim");
    genetic_distance::write_hap_map(command.map_prefix_, command.input_.autosome_num_, markers,
                                    command.runtime_.out_);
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
    cli::RuntimeScope runtime_scope(parsed.command_.runtime_);
    run_data_command(parsed.command_);
    return 0;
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
                             !cli::has_legacy_region_filter(command.region_);
    // BGEN/PGEN input has no GenotypeData path; make-bed with a single BGEN
    // file (with or without region filters) runs through the v2 converter
    // exactly like the raw --bgen --make-bed invocation.
    const bool bgen_make_bed = command.action_ == cli::DataAction::MakeBed &&
                               command.input_.has_bgen_input();
    if (v2_action || v2_make_bed || bgen_make_bed) {
        Geno::process_data(cli::geno_data_options(command));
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
