/*
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * GCTA options
 *
 * 2010-Present by Jian Yang <jian.yang.qt@gmail.com> and others
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 *
 */

#include "cli/LegacyOptions.h"

#include "analysis/reml/BivariateREMLWorkflow.h"
#include "analysis/cojo/COJOWorkflow.h"
#include "analysis/grm/DenseGRM.h"
#include "analysis/grm/GRM.h"
#include "analysis/grm/GRMAlignment.h"
#include "analysis/grm/GRMConstructionWorkflow.h"
#include "analysis/grm/GRMConversion.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/grm/GRMPruning.h"
#include "analysis/grm/GRMWorkflow.h"
#include "analysis/simulation/GWASSimulationWorkflow.h"
#include "analysis/population/GeneticDistance.h"
#include "analysis/he/HEAnalysis.h"
#include "analysis/ld/LD.h"
#include "analysis/ld/LDWorkflow.h"
#include "analysis/fastbat/MBATWorkflow.h"
#include "analysis/fastbat/acat.hpp"
#include "analysis/fastgwa/FastFAM.h"
#include "analysis/mlma/MLMAWorkflow.h"
#include "analysis/mendelian_randomization/GSMR.h"
#include "analysis/mendelian_randomization/MTCOJO.h"
#include "analysis/pca/PCA.h"
#include "analysis/pca/PCAdjustWorkflow.h"
#include "analysis/pca/PCProjectWorkflow.h"
#include "analysis/population/PopulationWorkflow.h"
#include "analysis/fastbat/SBATWorkflow.h"
#include "analysis/reml/SNPBLUPWorkflow.h"
#include "analysis/reml/UnivariateREMLWorkflow.h"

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
#include "cli/LegacyOptionSpec.h"
#include "cli/MlmaCli.h"
#include "cli/MrCli.h"
#include "cli/NextOptions.h"
#include "cli/OptionFile.h"
#include "cli/OptionParser.h"
#include "cli/OptionSpec.h"
#include "cli/PopulationCli.h"
#include "cli/RemlCli.h"
#include "cli/SimulationCli.h"

#include "data/individual/Geno.h"
#include "data/individual/GenotypeData.h"
#include "data/individual/Marker.h"
#include "data/individual/Pheno.h"
#include "data/individual/formats/RawIllumina.h"

#include "infra/Logger.h"
#include "infra/memory_info.h"
#include "infra/numeric_backend.h"

#include <omp.h>

#include <charconv>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <ostream>
#include <sstream>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

namespace {

struct LegacyInvocation {
    cli::LegacyGeneralOptions general_;
    cli::LegacyDataOptions data_;
    cli::LegacyGrmOptions grm_;
    cli::LegacyPopulationOptions population_;
    cli::LegacyLdOptions ld_;
    cli::LegacySimulationOptions simulation_;
    cli::LegacyRemlOptions reml_;
    cli::LegacyCojoOptions cojo_;
    cli::LegacyMlmaOptions mlma_;
    cli::LegacyBatOptions bat_;
};

constexpr double FREQ_THRESH = 0.2;

LegacyInvocation parse_legacy_invocation(int option_num, char* option_str[]) {
    LegacyInvocation invocation;

    int argc = option_num;
    std::vector<char*> argv(option_num + 2);
    for (int i = 0; i < option_num; i++) argv[i] = option_str[i];
    argv[option_num] = const_cast<char*>("gcta");
    argv[option_num + 1] = const_cast<char*>("gcta");
    LOGGER << "Accepted options:" << std::endl;
    for (int i = 1; i < argc; i++) {
        if (cli::legacy_option_registry().find(argv[i]) != nullptr) {
            const cli::ParseResult parsed = cli::parse_command_line(
                cli::legacy_option_registry(), argc - i + 1, argv.data() + i - 1,
                cli::UnknownOptionPolicy::Stop);
            for (const cli::ParsedOption& parsed_option : parsed.options_) {
                if (parsed_option.id_ >= static_cast<cli::OptionId>(
                                             cli::LegacyOptionId::FastBatLdCutoff)) {
                    cli::apply_legacy_bat_option(invocation.bat_, invocation.general_, parsed_option);
                } else if (parsed_option.id_ >= static_cast<cli::OptionId>(
                                                    cli::LegacyOptionId::CojoFile)) {
                    cli::apply_legacy_cojo_option(invocation.cojo_, parsed_option);
                } else if (parsed_option.id_ >= static_cast<cli::OptionId>(
                                                    cli::LegacyOptionId::Mlma)) {
                    cli::apply_legacy_mlma_option(invocation.mlma_, invocation.reml_,
                                                  invocation.general_, parsed_option);
                } else if (parsed_option.id_ >= static_cast<cli::OptionId>(
                                                    cli::LegacyOptionId::RemlBivar)) {
                    cli::apply_legacy_bivar_reml_option(invocation.reml_, invocation.general_,
                                                        parsed_option);
                } else if (parsed_option.id_ >= static_cast<cli::OptionId>(
                                                    cli::LegacyOptionId::HeReg)) {
                    cli::apply_legacy_reml_option(invocation.reml_, invocation.grm_,
                                                  invocation.general_, parsed_option);
                } else if (parsed_option.id_ >= static_cast<cli::OptionId>(
                                                    cli::LegacyOptionId::SimuQt)) {
                    cli::apply_legacy_simulation_option(invocation.simulation_, parsed_option);
                } else if (parsed_option.id_ >= static_cast<cli::OptionId>(
                                                    cli::LegacyOptionId::Ld)) {
                    cli::apply_legacy_ld_option(invocation.ld_, invocation.general_, parsed_option);
                } else if (parsed_option.id_ >= static_cast<cli::OptionId>(
                                                    cli::LegacyOptionId::Paa)) {
                    cli::apply_legacy_population_option(invocation.population_, invocation.grm_,
                                                        invocation.general_, parsed_option);
                } else if (parsed_option.id_ >= static_cast<cli::OptionId>(
                                                    cli::LegacyOptionId::Mgrm)) {
                    cli::apply_legacy_grm_option(invocation.grm_, invocation.general_, parsed_option);
                } else if (parsed_option.id_ >= static_cast<cli::OptionId>(
                                                    cli::LegacyOptionId::Bfile)) {
                    cli::apply_legacy_data_option(invocation.data_, invocation.general_, parsed_option);
                } else {
                    cli::apply_legacy_general_option(invocation.general_, parsed_option);
                }
            }
            if (!parsed.unknown_index_.has_value()) break;
            i += static_cast<int>(*parsed.unknown_index_) - 2;
            continue;
        }
        if (strcmp(argv[i], "gcta") == 0) break;
        else {
            std::stringstream errmsg;
            errmsg << "\n  invalid option \"" << argv[i] << "\".\n";
            LOGGER.e(0, errmsg.str());
        }
    }
    return invocation;
}

void validate_legacy_invocation(LegacyInvocation& invocation) {
    // conflicted options
    LOGGER << std::endl;
    if (invocation.data_.bfile2_flag_ && !invocation.data_.bfile_flag_) LOGGER.e(0, "the option --bfile2 should always go with the option --bfile.");
    if (invocation.data_.bfile_flag_ && invocation.grm_.grm_cutoff_ > -1.0) LOGGER.e(0, "the --grm-cutoff option is invalid when used in combination with the --bfile option.");
    if (invocation.grm_.m_grm_flag_) {
        if (invocation.grm_.grm_flag_) {
            invocation.grm_.grm_flag_ = false;
            LOGGER << "Warning: --grm option suppressed by the --mgrm option." << std::endl;
        }
        if (invocation.grm_.grm_cutoff_ > -1.0) {
            invocation.grm_.grm_cutoff_ = -2.0;
            LOGGER << "Warning: --grm-cutoff option suppressed by the --mgrm option." << std::endl;
        }
    }
    if (invocation.grm_.pca_flag_) {
        if (invocation.grm_.grm_adj_fac_ > -1.0) {
            invocation.grm_.grm_adj_fac_ = -2.0;
            LOGGER << "Warning: --grm-adj option suppressed by the --pca option." << std::endl;
        } else if (invocation.grm_.dosage_compen_ > -1) {
            invocation.grm_.grm_adj_fac_ = -2;
            LOGGER << "Warning: --dosage-compen option suppressed by the --pca option." << std::endl;
        }
    }
    if (!invocation.reml_.gxe_file_.empty() && !invocation.grm_.grm_flag_ && !invocation.grm_.m_grm_flag_) {
        LOGGER << "Warning: --gxe option is ignored because there is no --grm or --mgrm option specified." << std::endl;
        invocation.reml_.gxe_file_ = "";
    }
    if (invocation.reml_.pred_rand_eff_ && !invocation.grm_.grm_flag_ && !invocation.grm_.m_grm_flag_) {
        LOGGER << "Warning: --reml-pred-rand option is ignored because there is no --grm or --mgrm option specified." << std::endl;
        invocation.reml_.pred_rand_eff_ = false;
    }
    if (invocation.reml_.cv_blup_ && !invocation.grm_.grm_flag_ && !invocation.grm_.m_grm_flag_) {
        LOGGER << "Warning: --cvblup option is ignored because there is no --grm or --mgrm option specified." << std::endl;
        invocation.reml_.cv_blup_ = false;
    }
    if (invocation.reml_.cv_blup_ && invocation.reml_.pred_rand_eff_) {
        LOGGER << "Warning: --reml-pred-rand options is ignored because --cvblup does more than this option" << std::endl;
        invocation.reml_.pred_rand_eff_ = false;
    }

    if (invocation.grm_.dosage_compen_ > -1 && invocation.data_.update_sex_file_.empty()) LOGGER.e(0, "you need to specify the sex information for the individuals by the option --update-sex because of the use of the –dc option.");
    if (invocation.data_.bfile2_flag_ && invocation.data_.update_freq_file_.empty()) LOGGER.e(0, "you need to update the allele frequency by the option --update-freq because there are two datasets.");
    if ((invocation.data_.dose_beagle_flag_ || invocation.data_.dose_mach_flag_ || invocation.data_.dose_mach_gz_flag_) && invocation.grm_.dominance_flag_) LOGGER.e(0, "unable to calculate the GRM for dominance effect using imputed dosage data.");
    if (invocation.grm_.make_grm_xchar_flag_ && invocation.grm_.dominance_flag_) LOGGER.e(0, "unable to calculate the GRM for dominance effect for the X chromosome.");
    if (invocation.mlma_.mlma_flag_ || invocation.mlma_.mlma_loco_flag_) {
        if (!invocation.reml_.gxe_file_.empty()) LOGGER << "Warning: the option --gxe option is disabled in this analysis." << std::endl;
        if (!invocation.data_.update_sex_file_.empty()) LOGGER << "Warning: the option --update-sex option is disabled in this analysis." << std::endl;
        if (invocation.grm_.grm_adj_fac_ > -1.0) LOGGER << "Warning: the option --grm-adj option is disabled in this analysis." << std::endl;
        if (invocation.grm_.dosage_compen_ > -1.0) LOGGER << "Warning: the option --dc option is disabled in this analysis." << std::endl;
        if (invocation.reml_.est_fix_eff_) LOGGER << "Warning: the option --reml-est-fix option is disabled in this analysis." << std::endl;
        if (invocation.reml_.est_fix_eff_var_) LOGGER << "Warning: the option --reml-est-fix-varcov option is disabled in this analysis." << std::endl;
        if (invocation.reml_.pred_rand_eff_) LOGGER << "Warning: the option --reml-pred-rand option is disabled in this analysis." << std::endl;
        if (invocation.reml_.cv_blup_) LOGGER << "Warning: the option --cvblup option is disabled in this analysis." << std::endl;
        if (invocation.reml_.reml_lrt_flag_) LOGGER << "Warning: the option --reml-lrt option is disabled in this analysis." << std::endl;
    }
    if (invocation.reml_.bivar_reml_flag_ && invocation.reml_.prevalence_flag_) LOGGER.e(0, "--prevalence option is not compatible with --reml-bivar option. Please check the --reml-bivar-prevalence option!");

    if (invocation.population_.pcl_flag_ && invocation.population_.gwas_data_flag_) {
        invocation.population_.pcl_flag_ = false;
        invocation.population_.gwas_adj_pc_flag_ = true;
        invocation.general_.thread_flag_ = false;
    }
    // OpenMP
    if (invocation.general_.thread_flag_) {
        if (invocation.general_.thread_num_ == 1) LOGGER << "Note: This is a multi-thread program. You could specify the number of threads by the --thread-num option to speed up the computation if there are multiple processors in your machine." << std::endl;
        else LOGGER << "Note: the program will be running on " << invocation.general_.thread_num_ << " threads." << std::endl;
    }

    // set autosome
    if (invocation.data_.autosome_flag_) {
        if (invocation.data_.extract_chr_start_ == invocation.data_.extract_chr_end_ && invocation.data_.extract_chr_start_ != 0) {
            LOGGER << "Warning: --autosome option omitted. You have specified the chromosome to analysis." << std::endl;
        } else {
            invocation.data_.extract_chr_start_ = 1;
            invocation.data_.extract_chr_end_ = invocation.data_.autosome_num_;
        }
    }
    if (invocation.grm_.make_grm_xchar_flag_) invocation.data_.extract_chr_start_ = invocation.data_.extract_chr_end_ = (invocation.data_.autosome_num_ + 1);
}

bool run_raw_file_conversion(LegacyInvocation& invocation) {
    if (invocation.general_.raw_filename_file_.empty()) return false;
    if (invocation.general_.raw_summary_file_.empty()) LOGGER.e(0, "please input the summary information for the raw data files by the option --raw-summary.");
    raw_illumina::convert(invocation.general_.raw_summary_file_, invocation.general_.raw_filename_file_, invocation.general_.gc_cutoff_, invocation.data_.out_);
    return true;
}

bool run_hapmap_genetic_distance(const LegacyInvocation& invocation) {
    if (!invocation.data_.bfile_flag_ || !invocation.simulation_.hapmap_genet_dst_) return false;
    std::vector<genetic_distance::Marker> markers = genetic_distance::read_plink_bim(invocation.data_.bfile_ + ".bim");
    genetic_distance::write_hap_map(invocation.simulation_.hapmap_genet_dst_file_, invocation.data_.autosome_num_, markers, invocation.data_.out_);
    return true;
}

bool run_grm_terminal_path(const LegacyInvocation& invocation) {
    const bool grm_terminal = !invocation.data_.bfile_flag_ &&
                              !(invocation.data_.dose_beagle_flag_ || invocation.data_.dose_mach_flag_ || invocation.data_.dose_mach_gz_flag_) &&
                              !invocation.reml_.he_reg_flag_ && !invocation.reml_.he_reg_bivar_flag_ && !invocation.reml_.reml_flag_ && !invocation.reml_.bivar_reml_flag_ &&
                              (invocation.grm_.grm_flag_ || invocation.grm_.m_grm_flag_);

    const bool pure_grm_pca = grm_terminal && invocation.grm_.pca_flag_ && invocation.grm_.grm_flag_ && !invocation.grm_.m_grm_flag_ &&
                              invocation.data_.keep_indi_file_.empty() && invocation.data_.remove_indi_file_.empty() && !(invocation.grm_.grm_cutoff_ > -1.0);
    if (pure_grm_pca) {
        grm_merge::Samples samples;
        grm_merge::read_ids(invocation.grm_.grm_file_, true, samples);
        dense_grm::MatrixData matrix_data = dense_grm::read(
            invocation.grm_.grm_file_, static_cast<int>(samples.keep_.size()),
            invocation.grm_.grm_bin_flag_ || invocation.grm_.m_grm_bin_flag_, true, false);
        matrix_data.counts_.resize(0, 0);
        pca::write(matrix_data.matrix_, samples.family_ids_, samples.individual_ids_,
                   samples.keep_, invocation.data_.out_, invocation.grm_.out_pc_num_);
        return true;
    }

    const bool pure_grm_merge = grm_terminal && !invocation.grm_.pca_flag_ && invocation.grm_.make_grm_flag_ && invocation.grm_.m_grm_flag_ &&
                                invocation.data_.keep_indi_file_.empty() && invocation.data_.remove_indi_file_.empty() && invocation.data_.update_sex_file_.empty() &&
                                !(invocation.grm_.grm_cutoff_ > -1.0) && !(invocation.grm_.grm_adj_fac_ > -1.0) && !(invocation.grm_.dosage_compen_ > -1);
    if (pure_grm_merge) {
        grm_merge::merge(invocation.grm_.grm_file_, invocation.grm_.grm_bin_flag_ || invocation.grm_.m_grm_bin_flag_, invocation.data_.out_, invocation.grm_.grm_out_bin_flag_);
        return true;
    }

    const bool pure_single_grm = grm_terminal && invocation.grm_.grm_flag_ && !invocation.grm_.m_grm_flag_ && !invocation.grm_.pca_flag_ &&
                                 invocation.grm_.make_grm_flag_ && !invocation.grm_.align_grm_flag_ && !(invocation.grm_.b_k_threshold_ > -1) &&
                                 invocation.data_.keep_indi_file_.empty() && invocation.data_.remove_indi_file_.empty() && invocation.data_.update_sex_file_.empty() &&
                                 !(invocation.grm_.grm_cutoff_ > -1.0) && !(invocation.grm_.grm_adj_fac_ > -1.0) && !(invocation.grm_.dosage_compen_ > -1);
    if (pure_single_grm) {
        grm_conversion::convert(invocation.grm_.grm_file_, invocation.grm_.grm_bin_flag_ || invocation.grm_.m_grm_bin_flag_, invocation.data_.out_, invocation.grm_.grm_out_bin_flag_);
        return true;
    }

    const bool pure_grm_bk = grm_terminal && invocation.grm_.grm_flag_ && !invocation.grm_.m_grm_flag_ && !invocation.grm_.pca_flag_ &&
                             !invocation.grm_.make_grm_flag_ && !invocation.grm_.align_grm_flag_ && invocation.grm_.b_k_threshold_ > -1 &&
                             invocation.data_.keep_indi_file_.empty() && invocation.data_.remove_indi_file_.empty();
    if (pure_grm_bk) {
        grm_merge::Samples samples;
        const grm_merge::IdFile ids = grm_merge::read_ids(invocation.grm_.grm_file_, true, samples);
        dense_grm::MatrixData matrix_data = dense_grm::read(
            invocation.grm_.grm_file_, static_cast<int>(ids.ids_.size()),
            invocation.grm_.grm_bin_flag_ || invocation.grm_.m_grm_bin_flag_, false, false);
        grm_pruning::apply(matrix_data.matrix_, matrix_data.counts_, samples.keep_, invocation.grm_.b_k_threshold_, false);
        const dense_grm::Output output{matrix_data.matrix_, matrix_data.counts_,
                                       samples.family_ids_, samples.individual_ids_, samples.keep_};
        dense_grm::write(output, invocation.data_.out_, invocation.grm_.grm_out_bin_flag_);
        return true;
    }

    if (grm_terminal && !invocation.grm_.pca_flag_ && !invocation.grm_.make_grm_flag_ && invocation.grm_.align_grm_flag_) {
        grm_alignment::align(invocation.grm_.grm_file_, invocation.grm_.grm_bin_flag_ || invocation.grm_.m_grm_bin_flag_);
        return true;
    }
    return false;
}

LDWorkflow::Options ld_options(const LegacyInvocation& invocation) {
    LDWorkflow::Options options;
    options.step_ = invocation.ld_.ld_step_;
    options.window_size_ = invocation.ld_.ld_wind_;
    options.alpha_ = invocation.ld_.ld_sig_;
    options.include_q_ = invocation.ld_.ld_i_;
    options.save_ram_ = invocation.data_.save_ram_;
    options.rsq_cutoff_ = invocation.ld_.ld_rsq_cutoff_;
    options.dominance_ = invocation.grm_.dominance_flag_;
    options.multi_set_file_ = invocation.ld_.ld_score_multi_file_;
    options.region_file_ = invocation.ld_.ld_file_;
    options.segment_size_ = invocation.ld_.ld_seg_;
    options.pruning_cutoff_ = invocation.ld_.ld_prune_rsq_;
    options.adjust_ld_score_ = invocation.ld_.ldscore_adj_flag_;
    return options;
}

void run_ld(const LegacyInvocation& invocation, GenotypeData& genotype_data, LDWorkflow::Operation operation) {
    LDWorkflow::Options options = ld_options(invocation);
    options.operation_ = operation;
    LDWorkflow workflow(std::move(genotype_data), options);
    workflow.run();
}

PopulationWorkflow::Options population_options(const LegacyInvocation& invocation, PopulationWorkflow::Operation operation) {
    PopulationWorkflow::Options options;
    options.operation_ = operation;
    options.ancestral_allele_file_ = invocation.population_.paa_file_;
    options.include_all_ = invocation.grm_.ibc_all_;
    options.subpopulation_file_ = invocation.population_.subpopu_file_;
    return options;
}

void run_population(const LegacyInvocation& invocation, GenotypeData& genotype_data, PopulationWorkflow::Operation operation) {
    PopulationWorkflow workflow(std::move(genotype_data), population_options(invocation, operation));
    workflow.run();
}

GRMConstructionWorkflow::Options grm_construction_options(const LegacyInvocation& invocation) {
    GRMConstructionWorkflow::Options options;
    options.dominance_ = invocation.grm_.dominance_flag_;
    options.xchr_ = invocation.grm_.make_grm_xchar_flag_;
    options.inbred_ = invocation.grm_.make_grm_inbred_flag_;
    options.output_binary_ = invocation.grm_.grm_out_bin_flag_;
    options.method_ = invocation.grm_.make_grm_mtd_;
    options.association_only_ = false;
    options.diagonal_f3_ = invocation.grm_.make_grm_f3_flag_;
    options.subpopulation_file_ = invocation.population_.subpopu_file_;
    return options;
}

void run_grm_construction(const LegacyInvocation& invocation, GenotypeData& genotype_data) {
    GRMConstructionWorkflow workflow(std::move(genotype_data), grm_construction_options(invocation));
    workflow.run();
}

PCProjectWorkflow::Options pc_project_options(const LegacyInvocation& invocation, PCProjectWorkflow::Operation operation) {
    PCProjectWorkflow::Options options;
    options.operation_ = operation;
    options.pc_file_ = invocation.population_.pc_file_;
    options.project_file_ = invocation.population_.project_file_;
    options.project_n_ = invocation.population_.project_n_;
    return options;
}

void run_pc_project(const LegacyInvocation& invocation, GenotypeData& genotype_data, PCProjectWorkflow::Operation operation) {
    PCProjectWorkflow workflow(std::move(genotype_data), pc_project_options(invocation, operation));
    workflow.run();
}

void run_snp_blup(GenotypeData& genotype_data, SNPBLUPWorkflow::Operation operation) {
    SNPBLUPWorkflow::Options options;
    options.operation_ = operation;
    SNPBLUPWorkflow workflow(std::move(genotype_data), options);
    workflow.run();
}

COJOWorkflow::Options cojo_options(const LegacyInvocation& invocation) {
    COJOWorkflow::Options options;
    options.summary_file_ = invocation.cojo_.massoc_file_;
    options.window_size_ = invocation.cojo_.massoc_wind_;
    options.collinearity_ = invocation.cojo_.massoc_collinear_;
    options.genomic_control_ = invocation.cojo_.massoc_gc_flag_;
    options.genomic_control_value_ = invocation.cojo_.massoc_gc_val_;
    options.actual_genotypes_ = invocation.cojo_.massoc_actual_geno_flag_;
    options.frequency_threshold_ = FREQ_THRESH;
    return options;
}

void run_cojo(GenotypeData& genotype_data, COJOWorkflow::Options options) {
    COJOWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}

void run_sbat(const LegacyInvocation& invocation, GenotypeData& genotype_data, SBATWorkflow::Operation operation) {
    SBATWorkflow::Options options;
    options.operation_ = operation;
    options.summary_file_ = invocation.bat_.sbat_s_assoc_file_;
    options.gene_annotation_file_ = invocation.bat_.sbat_g_anno_file_;
    options.snpset_file_ = invocation.bat_.sbat_snpset_file_;
    options.window_size_ = invocation.bat_.sbat_wind_;
    options.segment_size_ = invocation.bat_.sbat_seg_size_;
    options.ld_cutoff_ = invocation.bat_.sbat_ld_cutoff_;
    options.write_snpset_ = invocation.bat_.sbat_write_snpset_;
    options.genomic_control_ = invocation.cojo_.massoc_gc_flag_;
    options.genomic_control_value_ = invocation.cojo_.massoc_gc_val_;
    options.frequency_threshold_ = FREQ_THRESH;
    SBATWorkflow workflow(std::move(genotype_data), options);
    workflow.run();
}

void run_mbat(const LegacyInvocation& invocation, GenotypeData& genotype_data, MBATWorkflow::Operation operation) {
    MBATWorkflow::Options options;
    options.operation_ = operation;
    options.summary_file_ = invocation.bat_.mbat_s_assoc_file_;
    options.gene_annotation_file_ = invocation.bat_.mbat_g_anno_file_;
    options.snpset_file_ = invocation.bat_.mbat_snpset_file_;
    options.window_size_ = invocation.bat_.mbat_wind_;
    options.svd_gamma_ = invocation.bat_.mbat_svd_gamma_;
    options.ld_cutoff_ = invocation.bat_.sbat_ld_cutoff_;
    options.write_snpset_ = invocation.bat_.mbat_write_snpset_;
    options.print_all_p_ = invocation.bat_.mbat_print_all_p_;
    options.genomic_control_ = invocation.cojo_.massoc_gc_flag_;
    options.genomic_control_value_ = invocation.cojo_.massoc_gc_val_;
    options.frequency_threshold_ = FREQ_THRESH;
    MBATWorkflow workflow(std::move(genotype_data), options);
    workflow.run();
}

GWASSimulationWorkflow::Options simulation_options(const LegacyInvocation& invocation) {
    GWASSimulationWorkflow::Options options;
    options.replicates_ = invocation.simulation_.simu_rep_;
    options.qtl_file_ = invocation.simulation_.simu_causal_;
    options.case_count_ = invocation.simulation_.simu_case_num_;
    options.control_count_ = invocation.simulation_.simu_control_num_;
    options.heritability_ = invocation.simulation_.simu_h2_;
    options.prevalence_ = invocation.simulation_.simu_k_;
    options.seed_ = invocation.simulation_.simu_seed_;
    options.output_causal_ = invocation.simulation_.simu_output_causal_;
    options.em_bayes_b_ = invocation.simulation_.simu_emb_flag_;
    options.effect_model_ = invocation.simulation_.simu_eff_mod_;
    return options;
}

void run_simulation(const LegacyInvocation& invocation, GenotypeData& genotype_data) {
    GWASSimulationWorkflow workflow(std::move(genotype_data), simulation_options(invocation));
    workflow.run();
}

MLMAWorkflow::Options mlma_options(const LegacyInvocation& invocation) {
    MLMAWorkflow::Options options;
    options.grm_file_ = invocation.grm_.grm_file_;
    options.multi_grm_ = invocation.grm_.m_grm_flag_;
    options.subtract_grm_file_ = invocation.mlma_.subtract_grm_file_;
    options.input_binary_ = invocation.grm_.grm_bin_flag_ || invocation.grm_.m_grm_bin_flag_;
    options.phenotype_file_ = invocation.reml_.phen_file_;
    options.quantitative_covariate_file_ = invocation.reml_.qcovar_file_;
    options.covariate_file_ = invocation.reml_.covar_file_;
    options.selected_trait_ = invocation.reml_.mphen_;
    options.max_iterations_ = invocation.reml_.max_iter_;
    options.prior_proportions_ = invocation.reml_.reml_priors_;
    options.prior_variances_ = invocation.reml_.reml_priors_var_;
    options.no_constraint_ = invocation.reml_.no_constrain_;
    options.within_family_ = invocation.reml_.within_family_;
    options.inbred_ = invocation.grm_.make_grm_inbred_flag_;
    options.no_adjust_covariates_ = invocation.mlma_.mlma_no_adj_covar_;
    options.reml_method_ = invocation.reml_.reml_mtd_;
    options.inversion_.method_ = invocation.reml_.reml_inv_method_;
    options.inversion_.diagonal_adjustment_ = invocation.reml_.reml_diag_v_adj_;
    options.inversion_.diagonal_multiplier_ = invocation.reml_.reml_diag_mul_;
    options.fixed_variance_ = invocation.reml_.reml_fixed_var_flag_;
    options.force_converge_ = invocation.reml_.reml_force_converge_flag_;
    options.no_converge_ = invocation.reml_.reml_no_converge_flag_;
    options.allow_constrained_run_ = invocation.reml_.reml_allow_constrain_run_;
    return options;
}

void run_mlma(const LegacyInvocation& invocation, GenotypeData& genotype_data) {
    MLMAWorkflow workflow(std::move(genotype_data), mlma_options(invocation));
    workflow.run();
}

void run_mlma_loco(const LegacyInvocation& invocation, GenotypeData& genotype_data) {
    MLMAWorkflow workflow(std::move(genotype_data), mlma_options(invocation));
    workflow.run_loco();
}

// Reads the fam/bim/bed filesets and applies the shared keep/remove/extract/
// update/maf chain. Shared verbatim by the legacy invocation and the new-CLI
// COJO runner so both see the same data state and log order.
void read_bfile_genotypes(LegacyInvocation& invocation, GenotypeData& genotype_data) {
    // Read the list, if there are multiple bfiles
    if (invocation.data_.bfile_flag_ == 2) invocation.data_.multi_bfiles_ = genotype_data.read_bfile_list(invocation.data_.bfile_list_);
    // Start to read the genotypes
    if (invocation.data_.bfile_flag_ == 1) genotype_data.read_famfile(invocation.data_.bfile_ + ".fam");
    else genotype_data.read_multi_famfiles(invocation.data_.multi_bfiles_);
    if (!invocation.data_.keep_indi_file_.empty()) genotype_data.keep_indi(invocation.data_.keep_indi_file_);
    if (!invocation.data_.remove_indi_file_.empty()) genotype_data.remove_indi(invocation.data_.remove_indi_file_);
    if (!invocation.data_.update_sex_file_.empty()) genotype_data.update_sex(invocation.data_.update_sex_file_);
    if (!invocation.reml_.blup_indi_file_.empty()) genotype_data.read_indi_blup(invocation.reml_.blup_indi_file_);
    if (invocation.data_.bfile_flag_ == 1) genotype_data.read_bimfile(invocation.data_.bfile_ + ".bim");
    else genotype_data.read_multi_bimfiles(invocation.data_.multi_bfiles_);
    if (!invocation.data_.extract_snp_file_.empty()) genotype_data.extract_snp(invocation.data_.extract_snp_file_);
    if (invocation.data_.extract_chr_start_ > 0) genotype_data.extract_chr(invocation.data_.extract_chr_start_, invocation.data_.extract_chr_end_);
    if (invocation.data_.extract_region_chr_ > 0) genotype_data.extract_region_bp(invocation.data_.extract_region_chr_, invocation.data_.extract_region_bp_, invocation.data_.extract_region_wind_);
    if (!invocation.data_.extract_snp_name_.empty()) {
        if (invocation.data_.extract_region_wind_ > 0) genotype_data.extract_region_snp(invocation.data_.extract_snp_name_, invocation.data_.extract_region_wind_);
        else genotype_data.extract_single_snp(invocation.data_.extract_snp_name_);
    }
    if (!invocation.data_.exclude_snp_file_.empty()) genotype_data.exclude_snp(invocation.data_.exclude_snp_file_);
    if (invocation.data_.exclude_region_chr_ > 0) genotype_data.exclude_region_bp(invocation.data_.exclude_region_chr_, invocation.data_.exclude_region_bp_, invocation.data_.extract_region_wind_);
    if (!invocation.data_.exclude_snp_name_.empty()) {
        if (invocation.data_.extract_region_wind_ > 0) genotype_data.exclude_region_snp(invocation.data_.exclude_snp_name_, invocation.data_.extract_region_wind_);
        else genotype_data.exclude_single_snp(invocation.data_.exclude_snp_name_);
    }
    if (!invocation.data_.update_ref_a_file_.empty()) genotype_data.update_ref_a(invocation.data_.update_ref_a_file_);
    if (invocation.ld_.ld_) genotype_data.read_ld_target_snps(invocation.ld_.ld_file_);
    if (invocation.data_.bfile_flag_ == 1) genotype_data.read_bedfile(invocation.data_.bfile_ + ".bed");
    else genotype_data.read_multi_bedfiles(invocation.data_.multi_bfiles_);

    if (!invocation.data_.update_imp_rsq_file_.empty()) genotype_data.update_imp_rsq(invocation.data_.update_imp_rsq_file_);
    if (!invocation.data_.update_freq_file_.empty()) genotype_data.update_freq(invocation.data_.update_freq_file_);
    if (invocation.data_.dose_rsq_cutoff_ > 0.0) genotype_data.filter_imp_rsq(invocation.data_.dose_rsq_cutoff_);
    if (invocation.data_.maf_ > 0) genotype_data.filter_snp_maf(invocation.data_.maf_);
    if (invocation.data_.max_maf_ > 0.0) genotype_data.filter_snp_max_maf(invocation.data_.max_maf_);
}

void run_bfile_invocation(LegacyInvocation& invocation, GenotypeData& genotype_data) {
    if (invocation.data_.bfile2_flag_) {
        LOGGER << "There are two datasets specified (in PLINK binary PED format).\nReading dataset 1 ..." << std::endl;
        if (invocation.data_.update_freq_file_.empty()) LOGGER.e(0, "since there are two datasets, you should update the allele frequencies calculated from the combined dataset.");
    }
    read_bfile_genotypes(invocation, genotype_data);

    if (invocation.data_.out_freq_flag_) genotype_data.save_freq(invocation.data_.out_ssq_flag_);
    else if (!invocation.population_.paa_file_.empty()) run_population(invocation, genotype_data, PopulationWorkflow::Operation::Paa);
    else if (invocation.grm_.ibc_) run_population(invocation, genotype_data, PopulationWorkflow::Operation::Ibc);
    else if (invocation.grm_.make_grm_flag_) run_grm_construction(invocation, genotype_data);
    else if (invocation.data_.recode_ || invocation.data_.recode_nomiss_ || invocation.data_.recode_std_) genotype_data.save_x_mat(invocation.data_.recode_nomiss_, invocation.data_.recode_std_);
    else if (invocation.ld_.ld_) run_ld(invocation, genotype_data, LDWorkflow::Operation::Blocks);
    else if (invocation.ld_.ld_prune_rsq_ > -1.0) run_ld(invocation, genotype_data, LDWorkflow::Operation::Prune);
    else if (invocation.ld_.ld_score_flag_) {
        if (invocation.ld_.ld_score_multi_file_.empty()) run_ld(invocation, genotype_data, LDWorkflow::Operation::MeanRsq);
        else run_ld(invocation, genotype_data, LDWorkflow::Operation::MultiSet);
    } else if (invocation.ld_.ld_mean_rsq_seg_flag_) run_ld(invocation, genotype_data, LDWorkflow::Operation::Region);
    else if (invocation.ld_.ld_max_rsq_flag_) run_ld(invocation, genotype_data, LDWorkflow::Operation::MaxRsq);
    else if (invocation.reml_.blup_snp_flag_) run_snp_blup(genotype_data, SNPBLUPWorkflow::Operation::HardCalls);
    else if (invocation.mlma_.mlma_flag_) run_mlma(invocation, genotype_data);
    else if (invocation.mlma_.mlma_loco_flag_) run_mlma_loco(invocation, genotype_data);
    else if (invocation.cojo_.massoc_slct_flag_ | invocation.cojo_.massoc_joint_flag_) {
        COJOWorkflow::Options options = cojo_options(invocation);
        options.operation_ = COJOWorkflow::Operation::Select;
        options.p_cutoff_ = invocation.cojo_.massoc_p_;
        options.top_snps_ = invocation.cojo_.massoc_top_snps_;
        options.joint_only_ = invocation.cojo_.massoc_joint_flag_;
        options.selection_algorithm_ = invocation.cojo_.massoc_mld_slct_alg_;
        options.conditional_output_threshold_ = invocation.cojo_.massoc_out_p_thresh_;
        run_cojo(genotype_data, options);
    } else if (!invocation.cojo_.massoc_cond_snplist_.empty()) {
        COJOWorkflow::Options options = cojo_options(invocation);
        options.operation_ = COJOWorkflow::Operation::Conditional;
        options.given_snplist_file_ = invocation.cojo_.massoc_cond_snplist_;
        options.conditional_output_threshold_ = invocation.cojo_.massoc_out_p_thresh_;
        run_cojo(genotype_data, options);
    } else if (invocation.cojo_.massoc_sblup_flag_) {
        COJOWorkflow::Options options = cojo_options(invocation);
        options.operation_ = COJOWorkflow::Operation::Sblup;
        options.sblup_lambda_ = invocation.cojo_.massoc_sblup_fac_;
        run_cojo(genotype_data, options);
    }

    else if (invocation.simulation_.simu_qt_flag_ || invocation.simulation_.simu_cc_) run_simulation(invocation, genotype_data);
    else if (invocation.data_.make_bed_flag_) genotype_data.save_plink();
    else if (invocation.population_.fst_flag_) run_population(invocation, genotype_data, PopulationWorkflow::Operation::Fst);
    else if (!invocation.bat_.sbat_s_assoc_file_.empty()) {
        if (!invocation.bat_.sbat_g_anno_file_.empty()) run_sbat(invocation, genotype_data, SBATWorkflow::Operation::Gene);
        else if (!invocation.bat_.sbat_snpset_file_.empty()) run_sbat(invocation, genotype_data, SBATWorkflow::Operation::Set);
        else if (invocation.bat_.sbat_seg_flag_) run_sbat(invocation, genotype_data, SBATWorkflow::Operation::Segment);
    } else if (!invocation.bat_.mbat_s_assoc_file_.empty()) {
        if (!invocation.bat_.mbat_g_anno_file_.empty()) run_mbat(invocation, genotype_data, MBATWorkflow::Operation::Gene);
        else if (!invocation.bat_.mbat_snpset_file_.empty()) run_mbat(invocation, genotype_data, MBATWorkflow::Operation::Set);
    } else if (invocation.population_.gwas_adj_pc_flag_) {
        invocation.population_.pcl_flag_ = false;
        PCAdjustWorkflow::Options options;
        options.list_file_ = invocation.population_.pcadjust_list_file_;
        options.pc_file_ = invocation.population_.pc_file_;
        options.frequency_threshold_ = FREQ_THRESH;
        options.window_size_ = invocation.population_.pc_adj_wind_size_;
        PCAdjustWorkflow workflow(std::move(genotype_data), options);
        workflow.run();
    } else if (invocation.population_.pcl_flag_) run_pc_project(invocation, genotype_data, PCProjectWorkflow::Operation::PcLoading);
    else if (invocation.population_.project_flag_) run_pc_project(invocation, genotype_data, PCProjectWorkflow::Operation::Project);
}

void read_dosage_genotypes(LegacyInvocation& invocation, GenotypeData& genotype_data) {
    if (invocation.data_.dose_mach_flag_) genotype_data.read_imp_info_mach(invocation.data_.dose_info_file_);
    else if (invocation.data_.dose_mach_gz_flag_) genotype_data.read_imp_info_mach_gz(invocation.data_.dose_info_file_);
    else if (invocation.data_.dose_beagle_flag_) genotype_data.read_imp_info_beagle(invocation.data_.dose_info_file_);
    if (!invocation.data_.extract_snp_file_.empty()) genotype_data.extract_snp(invocation.data_.extract_snp_file_);
    if (!invocation.data_.exclude_snp_file_.empty()) genotype_data.exclude_snp(invocation.data_.exclude_snp_file_);
    if (!invocation.data_.extract_snp_name_.empty()) genotype_data.extract_single_snp(invocation.data_.extract_snp_name_);
    if (!invocation.data_.exclude_snp_name_.empty()) genotype_data.exclude_single_snp(invocation.data_.exclude_snp_name_);
    if (invocation.data_.extract_chr_start_ > 0) LOGGER << "Warning: the option --chr, --autosome or --nonautosome is inactive for dosage data." << std::endl;
    if (!invocation.data_.update_ref_a_file_.empty()) genotype_data.update_ref_a(invocation.data_.update_ref_a_file_);
    if (invocation.data_.dose_mach_flag_) genotype_data.read_imp_dose_mach(invocation.data_.dose_file_, invocation.data_.keep_indi_file_, invocation.data_.remove_indi_file_, invocation.reml_.blup_indi_file_);
    else if (invocation.data_.dose_mach_gz_flag_) genotype_data.read_imp_dose_mach_gz(invocation.data_.dose_file_, invocation.data_.keep_indi_file_, invocation.data_.remove_indi_file_, invocation.reml_.blup_indi_file_);
    else if (invocation.data_.dose_beagle_flag_) genotype_data.read_imp_dose_beagle(invocation.data_.dose_file_, invocation.data_.keep_indi_file_, invocation.data_.remove_indi_file_, invocation.reml_.blup_indi_file_);
    if (!invocation.data_.update_sex_file_.empty()) genotype_data.update_sex(invocation.data_.update_sex_file_);
    if (!invocation.data_.update_imp_rsq_file_.empty()) genotype_data.update_imp_rsq(invocation.data_.update_imp_rsq_file_);
    if (!invocation.data_.update_freq_file_.empty()) genotype_data.update_freq(invocation.data_.update_freq_file_);
    if (invocation.data_.dose_rsq_cutoff_ > 0.0) genotype_data.filter_imp_rsq(invocation.data_.dose_rsq_cutoff_);
    if (invocation.data_.maf_ > 0.0) genotype_data.filter_snp_maf(invocation.data_.maf_);
    if (invocation.data_.max_maf_ > 0.0) genotype_data.filter_snp_max_maf(invocation.data_.max_maf_);
}

void run_dosage_invocation(LegacyInvocation& invocation, GenotypeData& genotype_data) {
    if (invocation.cojo_.massoc_slct_flag_ | invocation.cojo_.massoc_joint_flag_ | !invocation.cojo_.massoc_cond_snplist_.empty() | invocation.cojo_.massoc_sblup_flag_) LOGGER.e(0, "the --dosage option can't be used in combination with the --cojo options.");
    read_dosage_genotypes(invocation, genotype_data);
    if (invocation.data_.out_freq_flag_) genotype_data.save_freq(invocation.data_.out_ssq_flag_);
    else if (invocation.grm_.make_grm_flag_) run_grm_construction(invocation, genotype_data);
    else if (invocation.data_.recode_ || invocation.data_.recode_nomiss_ || invocation.data_.recode_std_) genotype_data.save_x_mat(invocation.data_.recode_nomiss_, invocation.data_.recode_std_);
    else if (invocation.ld_.ld_prune_rsq_ > -1.0) run_ld(invocation, genotype_data, LDWorkflow::Operation::Prune);
    else if (invocation.ld_.ld_score_flag_) {
        if (invocation.ld_.ld_score_multi_file_.empty()) run_ld(invocation, genotype_data, LDWorkflow::Operation::MeanRsq);
        else run_ld(invocation, genotype_data, LDWorkflow::Operation::MultiSet);
    } else if (invocation.ld_.ld_max_rsq_flag_) run_ld(invocation, genotype_data, LDWorkflow::Operation::MaxRsq);
    else if (invocation.reml_.blup_snp_flag_) run_snp_blup(genotype_data, SNPBLUPWorkflow::Operation::Dosage);
    else if (invocation.simulation_.simu_qt_flag_ || invocation.simulation_.simu_cc_) run_simulation(invocation, genotype_data);
    else if (invocation.data_.make_bed_flag_) genotype_data.save_plink();
    else if (invocation.population_.fst_flag_) run_population(invocation, genotype_data, PopulationWorkflow::Operation::Fst);
    else if (invocation.mlma_.mlma_flag_) run_mlma(invocation, genotype_data);
    else if (invocation.mlma_.mlma_loco_flag_) run_mlma_loco(invocation, genotype_data);
}

void run_he_reml_invocation(const LegacyInvocation& invocation) {
    if (invocation.reml_.he_reg_flag_) {
        he_analysis::Options options;
        options.grm_file_ = invocation.grm_.grm_file_;
        options.multi_grm_ = invocation.grm_.m_grm_flag_;
        options.phenotype_file_ = invocation.reml_.phen_file_;
        options.keep_file_ = invocation.data_.keep_indi_file_;
        options.remove_file_ = invocation.data_.remove_indi_file_;
        options.selected_trait_ = invocation.reml_.mphen_;
        options.output_prefix_ = invocation.data_.out_;
        he_analysis::run_univariate(options);
    } else if (invocation.reml_.he_reg_bivar_flag_) {
        he_analysis::Options options;
        options.grm_file_ = invocation.grm_.grm_file_;
        options.multi_grm_ = invocation.grm_.m_grm_flag_;
        options.phenotype_file_ = invocation.reml_.phen_file_;
        options.keep_file_ = invocation.data_.keep_indi_file_;
        options.remove_file_ = invocation.data_.remove_indi_file_;
        options.selected_trait_ = invocation.reml_.mphen_;
        options.second_trait_ = invocation.reml_.mphen2_;
        options.output_prefix_ = invocation.data_.out_;
        he_analysis::run_bivariate(options);
    } else if ((invocation.reml_.reml_flag_ || invocation.reml_.bivar_reml_flag_) && invocation.reml_.phen_file_.empty()) LOGGER.e(0, "\n a phenotype file is required for reml analysis.\n");
    else if (invocation.reml_.bivar_reml_flag_) {
        bivariate_reml_workflow::Options options;
        options.grm_file_ = invocation.grm_.grm_file_;
        options.multi_grm_ = invocation.grm_.m_grm_flag_;
        options.input_binary_ = invocation.grm_.grm_bin_flag_ || invocation.grm_.m_grm_bin_flag_;
        options.phenotype_file_ = invocation.reml_.phen_file_;
        options.selected_trait_ = invocation.reml_.mphen_;
        options.second_trait_ = invocation.reml_.mphen2_;
        options.quantitative_covariate_file_ = invocation.reml_.qcovar_file_;
        options.covariate_file_ = invocation.reml_.covar_file_;
        options.keep_file_ = invocation.data_.keep_indi_file_;
        options.remove_file_ = invocation.data_.remove_indi_file_;
        options.sex_file_ = invocation.data_.update_sex_file_;
        options.cutoff_ = invocation.grm_.grm_cutoff_;
        options.adjustment_factor_ = invocation.grm_.grm_adj_fac_;
        options.dosage_compensation_ = invocation.grm_.dosage_compen_;
        options.predict_random_effects_ = invocation.reml_.pred_rand_eff_;
        options.estimate_fixed_effects_ = invocation.reml_.est_fix_eff_;
        options.estimate_fixed_effect_variance_ = invocation.reml_.est_fix_eff_var_;
        options.reml_method_ = invocation.reml_.reml_mtd_;
        options.max_iterations_ = invocation.reml_.max_iter_;
        options.inversion_.method_ = invocation.reml_.reml_inv_method_;
        options.inversion_.diagonal_adjustment_ = invocation.reml_.reml_diag_v_adj_;
        options.inversion_.diagonal_multiplier_ = invocation.reml_.reml_diag_mul_;
        options.prior_proportions_ = invocation.reml_.reml_priors_;
        options.prior_variances_ = invocation.reml_.reml_priors_var_;
        options.prevalence_ = invocation.reml_.prevalence_;
        options.second_prevalence_ = invocation.reml_.prevalence2_;
        options.no_constraint_ = invocation.reml_.no_constrain_;
        options.ignore_residual_covariance_ = invocation.reml_.ignore_ce_;
        options.fixed_correlation_values_ = invocation.reml_.fixed_rg_val_;
        options.no_correlation_constraint_ = invocation.reml_.bivar_no_constrain_;
        options.fixed_variance_ = invocation.reml_.reml_fixed_var_flag_;
        options.force_converge_ = invocation.reml_.reml_force_converge_flag_;
        options.no_converge_ = invocation.reml_.reml_no_converge_flag_;
        options.allow_constrained_run_ = invocation.reml_.reml_allow_constrain_run_;
        options.cross_validation_ = invocation.reml_.cv_blup_;
        options.output_prefix_ = invocation.data_.out_;
        bivariate_reml_workflow::run(options);
    } else if (invocation.reml_.reml_flag_) {
        univariate_reml_workflow::Options options;
        options.grm_file_ = invocation.grm_.grm_file_;
        options.multi_grm_ = invocation.grm_.m_grm_flag_;
        options.input_binary_ = invocation.grm_.grm_bin_flag_ || invocation.grm_.m_grm_bin_flag_;
        options.phenotype_file_ = invocation.reml_.phen_file_;
        options.selected_trait_ = invocation.reml_.mphen_;
        options.quantitative_covariate_file_ = invocation.reml_.qcovar_file_;
        options.covariate_file_ = invocation.reml_.covar_file_;
        options.quantitative_environment_file_ = invocation.reml_.qgxe_file_;
        options.environment_file_ = invocation.reml_.gxe_file_;
        options.keep_file_ = invocation.data_.keep_indi_file_;
        options.remove_file_ = invocation.data_.remove_indi_file_;
        options.sex_file_ = invocation.data_.update_sex_file_;
        options.weight_file_ = invocation.reml_.weight_file_;
        options.cutoff_ = invocation.grm_.grm_cutoff_;
        options.adjustment_factor_ = invocation.grm_.grm_adj_fac_;
        options.dosage_compensation_ = invocation.grm_.dosage_compen_;
        options.predict_random_effects_ = invocation.reml_.pred_rand_eff_;
        options.estimate_fixed_effects_ = invocation.reml_.est_fix_eff_;
        options.estimate_fixed_effect_variance_ = invocation.reml_.est_fix_eff_var_;
        options.reml_method_ = invocation.reml_.reml_mtd_;
        options.max_iterations_ = invocation.reml_.max_iter_;
        options.inversion_.method_ = invocation.reml_.reml_inv_method_;
        options.inversion_.diagonal_adjustment_ = invocation.reml_.reml_diag_v_adj_;
        options.inversion_.diagonal_multiplier_ = invocation.reml_.reml_diag_mul_;
        options.prior_proportions_ = invocation.reml_.reml_priors_;
        options.prior_variances_ = invocation.reml_.reml_priors_var_;
        options.reduced_component_drop_ = invocation.reml_.reml_drop_;
        options.no_likelihood_ratio_test_ = invocation.reml_.no_lrt_;
        options.prevalence_ = invocation.reml_.prevalence_;
        options.no_constraint_ = invocation.reml_.no_constrain_;
        options.association_only_ = invocation.mlma_.mlma_flag_;
        options.within_family_ = invocation.reml_.within_family_;
        options.bending_ = invocation.reml_.reml_bending_;
        options.unit_diagonal_ = invocation.reml_.reml_diag_one_;
        options.fixed_variance_ = invocation.reml_.reml_fixed_var_flag_;
        options.force_converge_ = invocation.reml_.reml_force_converge_flag_;
        options.no_converge_ = invocation.reml_.reml_no_converge_flag_;
        options.allow_constrained_run_ = invocation.reml_.reml_allow_constrain_run_;
        options.cross_validation_ = invocation.reml_.cv_blup_;
        options.output_prefix_ = invocation.data_.out_;
        univariate_reml_workflow::run(options);
    }
}

void run_grm_workflow_invocation(LegacyInvocation& invocation, GenotypeData& genotype_data) {
    if (invocation.grm_.grm_flag_ || invocation.grm_.m_grm_flag_) {
        if (invocation.grm_.pca_flag_ || invocation.grm_.make_grm_flag_ || invocation.grm_.b_k_threshold_ > -1) {
            grm_workflow::Options grm_options;
            grm_options.grm_file_ = invocation.grm_.grm_file_;
            grm_options.multi_grm_ = invocation.grm_.m_grm_flag_;
            grm_options.keep_file_ = invocation.data_.keep_indi_file_;
            grm_options.remove_file_ = invocation.data_.remove_indi_file_;
            grm_options.input_binary_ = invocation.grm_.grm_bin_flag_ || invocation.grm_.m_grm_bin_flag_;
            grm_options.output_binary_ = invocation.grm_.grm_out_bin_flag_;
            grm_options.output_prefix_ = invocation.data_.out_;
            if (invocation.grm_.pca_flag_) {
                grm_options.operation_ = grm_workflow::Operation::Pca;
                grm_options.cutoff_ = invocation.grm_.grm_cutoff_;
                grm_options.pc_count_ = invocation.grm_.out_pc_num_;
            } else if (invocation.grm_.make_grm_flag_) {
                grm_options.sex_file_ = invocation.data_.update_sex_file_;
                grm_options.cutoff_ = invocation.grm_.grm_cutoff_;
                grm_options.adjustment_factor_ = invocation.grm_.grm_adj_fac_;
                grm_options.dosage_compensation_ = invocation.grm_.dosage_compen_;
            } else {
                grm_options.operation_ = grm_workflow::Operation::PruneBigK;
                grm_options.big_k_threshold_ = invocation.grm_.b_k_threshold_;
            }
            grm_workflow::run(grm_options);
        }
    } else if (invocation.ld_.ld_mean_rsq_seg_flag_) {
        run_ld(invocation, genotype_data, LDWorkflow::Operation::Region);
    } else {
        LOGGER.e(0, "no analysis has been launched by the option(s).\n");
    }
}

void dispatch_legacy_invocation(LegacyInvocation& invocation) {
    // Implement
    LOGGER << std::endl;
    if (run_raw_file_conversion(invocation)) return;
    if (run_hapmap_genetic_distance(invocation)) return;
    if (run_grm_terminal_path(invocation)) return;

    auto* pter_gcta = new GenotypeData(invocation.data_.autosome_num_, invocation.grm_.rm_high_ld_cutoff_, invocation.data_.out_);
    if (invocation.grm_.grm_bin_flag_ || invocation.grm_.m_grm_bin_flag_) pter_gcta->enable_grm_bin_flag();
    if (invocation.data_.bfile_flag_) {
        run_bfile_invocation(invocation, *pter_gcta);
    } else if (invocation.data_.dose_beagle_flag_ || invocation.data_.dose_mach_flag_ || invocation.data_.dose_mach_gz_flag_) {
        run_dosage_invocation(invocation, *pter_gcta);
    } else if (invocation.reml_.he_reg_flag_ || invocation.reml_.he_reg_bivar_flag_ || invocation.reml_.reml_flag_ || invocation.reml_.bivar_reml_flag_) {
        run_he_reml_invocation(invocation);
    } else {
        run_grm_workflow_invocation(invocation, *pter_gcta);
    }

    delete pter_gcta;
}

// Whether the current next run passed --verbose. prepare_next_runtime records
// it and cli::finish_next consumes it, because the runner signatures carry
// only the typed commands.
bool next_verbose_report = false;

// Prepares the process runtime for one new-CLI next run: the explicit
// --threads value wins, else OMP_NUM_THREADS, else 1; the choice is pinned
// into the environment before OpenMP reads it and the log opens beside the
// output prefix. New next runners share this; the legacy option()/main path
// keeps its own runtime setup.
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

// Maps the typed next-CLI slices onto the shared data-layer state so the next
// runners feed the same read_bfile_genotypes loader as the legacy path.
void apply_next_input(const cli::GenotypeInputOptions& input, const cli::RuntimeOptions& runtime,
                      cli::LegacyDataOptions& data) {
    data.out_ = runtime.out_;
    if (!input.bfile_.empty()) {
        data.bfile_flag_ = 1;
        data.bfile_ = input.bfile_;
    } else if (!input.mbfile_.empty()) {
        data.bfile_flag_ = 2;
        data.bfile_list_ = input.mbfile_;
    }
    data.keep_indi_file_ = input.keep_file_;
    data.remove_indi_file_ = input.remove_file_;
    data.extract_snp_file_ = input.extract_file_;
    data.exclude_snp_file_ = input.exclude_file_;
    data.extract_chr_start_ = input.chr_;
    data.extract_chr_end_ = input.chr_end_ > 0 ? input.chr_end_ : input.chr_;
    data.autosome_flag_ = input.autosome_;
    data.maf_ = input.maf_;
    data.max_maf_ = input.max_maf_;
    data.update_ref_a_file_ = input.update_ref_allele_file_;
    data.update_freq_file_ = input.update_freq_file_;
    data.update_sex_file_ = input.update_sex_file_;
    data.autosome_num_ = input.autosome_num_;
}

void apply_next_dosage_input(const cli::DosageInputOptions& dosage, cli::LegacyDataOptions& data) {
    if (dosage.dose_file_.empty()) return;
    data.dose_file_ = dosage.dose_file_;
    data.dose_info_file_ = dosage.info_file_;
    data.dose_mach_flag_ = dosage.format_ == cli::DosageFormat::Mach;
    data.dose_mach_gz_flag_ = dosage.format_ == cli::DosageFormat::MachGz;
    data.dose_beagle_flag_ = dosage.format_ == cli::DosageFormat::Beagle;
    data.dose_rsq_cutoff_ = dosage.imput_rsq_;
    data.update_imp_rsq_file_ = dosage.update_imput_rsq_file_;
}

// The legacy validation widens --autosome to the full autosome span, or keeps
// an explicit --chr and warns that --autosome was dropped. Shared verbatim by
// the next runners; the X-chromosome override of a runner applies afterwards.
void apply_next_autosome(cli::LegacyDataOptions& data) {
    if (!data.autosome_flag_) return;
    if (data.extract_chr_start_ == data.extract_chr_end_ && data.extract_chr_start_ != 0) {
        LOGGER << "Warning: --autosome option omitted. You have specified the chromosome to analysis." << std::endl;
    } else {
        data.extract_chr_start_ = 1;
        data.extract_chr_end_ = data.autosome_num_;
    }
}

void read_next_genotypes(const cli::DosageInputOptions& dosage, LegacyInvocation& invocation,
                         GenotypeData& genotype_data) {
    apply_next_dosage_input(dosage, invocation.data_);
    if (!invocation.data_.dose_file_.empty()) {
        read_dosage_genotypes(invocation, genotype_data);
        return;
    }
    apply_next_autosome(invocation.data_);
    read_bfile_genotypes(invocation, genotype_data);
}

std::string format_mr_filter(double value) {
    char buffer[64];
    const auto converted = std::to_chars(buffer, buffer + sizeof(buffer), value, std::chars_format::general,
                                         std::numeric_limits<double>::max_digits10);
    if (converted.ec != std::errc()) LOGGER.e(0, "failed to format the MR genotype filter.");
    return std::string(buffer, converted.ptr);
}

void configure_mr_reference(const cli::MrCommand& command) {
    std::map<std::string, std::vector<std::string>> options;
    options["--out"] = {command.runtime_.out_};
    if (!command.input_.bfile_.empty()) options["--bfile"] = {command.input_.bfile_};
    else options["--mbfile"] = {command.input_.mbfile_};
    const std::pair<const char*, const std::string cli::GenotypeInputOptions::*> file_options[] = {
        {"--keep", &cli::GenotypeInputOptions::keep_file_},
        {"--remove", &cli::GenotypeInputOptions::remove_file_},
        {"--extract", &cli::GenotypeInputOptions::extract_file_},
        {"--exclude", &cli::GenotypeInputOptions::exclude_file_},
        {"--update-ref-allele", &cli::GenotypeInputOptions::update_ref_allele_file_},
        {"--update-freq", &cli::GenotypeInputOptions::update_freq_file_},
    };
    for (const auto& [flag, member] : file_options) {
        const std::string& value = command.input_.*member;
        if (!value.empty()) options[flag] = {value};
    }
    if (command.input_.chr_ != 0) options["--chr"] = {std::to_string(command.input_.chr_)};
    if (command.input_.autosome_) options["--autosome"] = {};
    if (command.maf_given_) options["--maf"] = {format_mr_filter(command.input_.maf_)};
    if (command.max_maf_given_) options["--max-maf"] = {format_mr_filter(command.input_.max_maf_)};

    Pheno::register_option(options);
    Marker::register_option(options);
    Geno::register_option(options);
}

void configure_ld_matrix(const cli::LdCommand& command) {
    std::map<std::string, std::vector<std::string>> options;
    options["--out"] = {command.runtime_.out_};
    if (!command.input_.bfile_.empty()) options["--bfile"] = {command.input_.bfile_};
    else options["--mbfile"] = {command.input_.mbfile_};
    const std::pair<const char*, const std::string cli::GenotypeInputOptions::*> file_options[] = {
        {"--keep", &cli::GenotypeInputOptions::keep_file_},
        {"--remove", &cli::GenotypeInputOptions::remove_file_},
        {"--extract", &cli::GenotypeInputOptions::extract_file_},
        {"--exclude", &cli::GenotypeInputOptions::exclude_file_},
        {"--update-ref-allele", &cli::GenotypeInputOptions::update_ref_allele_file_},
        {"--update-freq", &cli::GenotypeInputOptions::update_freq_file_},
    };
    for (const auto& [flag, member] : file_options) {
        const std::string& value = command.input_.*member;
        if (!value.empty()) options[flag] = {value};
    }
    if (command.input_.chr_ != 0) options["--chr"] = {std::to_string(command.input_.chr_)};
    if (command.input_.autosome_) options["--autosome"] = {};
    options["--autosome-num"] = {std::to_string(command.input_.autosome_num_)};
    if (command.maf_given_) options["--maf"] = {format_mr_filter(command.input_.maf_)};
    if (command.max_maf_given_) options["--max-maf"] = {format_mr_filter(command.input_.max_maf_)};

    Pheno::register_option(options);
    Marker::register_option(options);
    Geno::register_option(options);
}

void run_ld_matrix_command(const cli::LdCommand& command) {
    configure_ld_matrix(command);
    LD::Options options;
    options.output_file_ = command.runtime_.out_ + ".zld";
    options.window_kb_ = command.matrix_window_kb_;
    options.r2_ = command.r2_;
    LD::process_main(options);
}

void apply_next_regions(const cli::DataRegionOptions& region, cli::LegacyDataOptions& data) {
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

} // namespace

// Closes one successful next-family run: with --verbose it prints the same
// peak and virtual memory report as the legacy main path, then returns the
// run's exit code. Help output, usage errors and the independent ACAT
// early-exit return before this point, so they never print the report.
int cli::finish_next(int exit_code) {
    #ifdef __linux__
    if (next_verbose_report) {
        float vmem = roundf(1000.0 * get_vm_peak_kb() / 1024 / 1024) / 1000.0;
        float mem = roundf(1000.0 * get_mem_peak_kb() / 1024 / 1024) / 1000.0;
        LOGGER.setprecision(3);
        LOGGER << "Peak memory: " << mem << " GB; Virtual memory: " << vmem << " GB." << std::endl;
    }
    #endif
    return exit_code;
}

int cli::run_next_blup_snp(int argc, char* argv[]) {
    if (argc < 3 || std::string(argv[2]) != "blup-snp") {
        LOGGER.m(0, "Error: next requires gcta64 next blup-snp <indi-blup-file> [options]");
        return 2;
    }
    const cli::BlupSnpParseResult parsed = cli::parse_blup_snp_command(argc - 2, argv + 2);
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
    if (argc < 3 || std::string(argv[2]) != "cojo") {
        LOGGER.m(0, "Error: next requires a cojo command: "
                    "gcta64 next cojo select|joint [options] | gcta64 next cojo cond <snplist> "
                    "[options] | gcta64 next cojo sblup <lambda> [options]");
        return 2;
    }
    const cli::CojoParseResult parsed = cli::parse_cojo_command(argc - 2, argv + 2);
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
    if (argc < 3 || std::string(argv[2]) != "grm") {
        LOGGER.m(0, "Error: next requires a grm command: gcta64 next grm <command> [options]");
        return 2;
    }
    const cli::GrmParseResult parsed = cli::parse_grm_command(argc - 2, argv + 2);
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
    if (argc < 3 || std::string(argv[2]) != "reml") {
        LOGGER.m(0, "Error: next requires a reml command: "
                    "gcta64 next reml univariate [options] | gcta64 next reml bivariate "
                    "[trait1 trait2] [options]");
        return 2;
    }
    const cli::RemlParseResult parsed = cli::parse_reml_command(argc - 2, argv + 2);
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
    if (argc < 3 || std::string(argv[2]) != "he") {
        LOGGER.m(0, "Error: next requires a he command: "
                    "gcta64 next he univariate [options] | gcta64 next he bivariate "
                    "[trait1 trait2] [options]");
        return 2;
    }
    const cli::HeParseResult parsed = cli::parse_he_command(argc - 2, argv + 2);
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
    if (argc < 3 || std::string(argv[2]) != "mlma") {
        LOGGER.m(0, "Error: next requires an mlma command: "
                    "gcta64 next mlma model [options] | gcta64 next mlma loco [options]");
        return 2;
    }
    const cli::MlmaParseResult parsed = cli::parse_mlma_command(argc - 2, argv + 2);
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
    if (argc < 3 || std::string(argv[2]) != "fastgwa") {
        LOGGER.m(0, "Error: next requires a fastgwa command: "
                    "gcta64 next fastgwa lr|mlm|exact|binary [options] | "
                    "gcta64 next fastgwa load-model <model-prefix> [options]");
        return 2;
    }
    const cli::FastGwaParseResult parsed = cli::parse_fastgwa_command(argc - 2, argv + 2);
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
    const cli::PopulationParseResult parsed = cli::parse_population_command(argc - 2, argv + 2);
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
    const cli::BatParseResult parsed = cli::parse_bat_command(argc - 2, argv + 2);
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
    LegacyInvocation invocation;
    apply_next_input(command.input_, command.runtime_, invocation.data_);
    apply_next_autosome(invocation.data_);

    GenotypeData genotype_data(invocation.data_.autosome_num_, invocation.grm_.rm_high_ld_cutoff_, invocation.data_.out_);
    read_bfile_genotypes(invocation, genotype_data);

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
    LegacyInvocation invocation;
    apply_next_input(command.input_, command.runtime_, invocation.data_);
    apply_next_autosome(invocation.data_);

    GenotypeData genotype_data(invocation.data_.autosome_num_, invocation.grm_.rm_high_ld_cutoff_, invocation.data_.out_);
    read_bfile_genotypes(invocation, genotype_data);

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
    if (argc < 3 || std::string(argv[2]) != "ld") {
        LOGGER.m(0, "Error: next requires an ld command");
        return 2;
    }
    const cli::LdParseResult parsed = cli::parse_ld_command(argc - 2, argv + 2);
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
    if (argc < 3 || std::string(argv[2]) != "simu") {
        LOGGER.m(0, "Error: next requires a simu command: gcta64 next simu qt|cc [options]");
        return 2;
    }
    const cli::SimulationParseResult parsed = cli::parse_simulation_command(argc - 2, argv + 2);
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
    if (argc < 3 || std::string(argv[2]) != "hapmap-distance") {
        LOGGER.m(0, "Error: next requires a hapmap-distance command");
        return 2;
    }
    const cli::HapmapDistanceParseResult parsed = cli::parse_hapmap_distance_command(argc - 2, argv + 2);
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
    if (argc < 3 || (std::string(argv[2]) != "gsmr" && std::string(argv[2]) != "mtcojo")) {
        LOGGER.m(0, "Error: next requires a gsmr or mtcojo command");
        return 2;
    }
    const cli::MrParseResult parsed = cli::parse_mr_command(argc - 2, argv + 2);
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
    if (argc < 3 || (std::string(argv[2]) != "erm" && std::string(argv[2]) != "ecojo")) {
        LOGGER.m(0, "Error: next requires an erm or ecojo command");
        return 2;
    }
    const cli::EqtlParseResult parsed = cli::parse_eqtl_command(argc - 2, argv + 2);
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
    LegacyInvocation invocation;
    apply_next_input(command.input_, command.runtime_, invocation.data_);
    invocation.reml_.blup_indi_file_ = command.indi_blup_file_;

    GenotypeData genotype_data(invocation.data_.autosome_num_, invocation.grm_.rm_high_ld_cutoff_,
                               invocation.data_.out_);
    read_next_genotypes(command.dosage_, invocation, genotype_data);

    SNPBLUPWorkflow::Options options;
    options.operation_ = command.dosage_.dose_file_.empty() ? SNPBLUPWorkflow::Operation::HardCalls
                                                            : SNPBLUPWorkflow::Operation::Dosage;
    SNPBLUPWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}

int cli::run_next_data(int argc, char* argv[]) {
    if (argc < 3 || std::string(argv[2]) != "data") {
        LOGGER.m(0, "Error: next requires a data command");
        return 2;
    }
    const cli::DataParseResult parsed = cli::parse_data_command(argc - 2, argv + 2);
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
    LegacyInvocation invocation;
    apply_next_input(command.input_, command.runtime_, invocation.data_);

    // The parser validates every option value; the loader only needs the
    // autosome/chromosome interaction of the legacy validation.
    apply_next_autosome(invocation.data_);

    GenotypeData genotype_data(invocation.data_.autosome_num_, invocation.grm_.rm_high_ld_cutoff_, invocation.data_.out_);
    read_bfile_genotypes(invocation, genotype_data);

    // The typed command maps straight onto the workflow options; no legacy
    // argv or LegacyCojoOptions detour, and fields without a new-CLI option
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

    if (command.use_v2_module_) {
        GRM::ConstructionOptions options;
        options.bfile_ = command.input_.bfile_;
        options.mbfile_ = command.input_.mbfile_;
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

    LegacyInvocation invocation;
    apply_next_input(command.input_, command.runtime_, invocation.data_);
    invocation.grm_.rm_high_ld_cutoff_ = command.rm_high_ld_;

    // The parser validates every option value; the loader only needs the
    // autosome/chromosome interaction of the legacy validation. The
    // X-chromosome selection overrides any autosome span like the legacy
    // validation does.
    apply_next_autosome(invocation.data_);
    if (command.xchr_) invocation.data_.extract_chr_start_ = invocation.data_.extract_chr_end_ = invocation.data_.autosome_num_ + 1;

    GenotypeData genotype_data(invocation.data_.autosome_num_, invocation.grm_.rm_high_ld_cutoff_, invocation.data_.out_);
    read_bfile_genotypes(invocation, genotype_data);

    // The typed command maps straight onto the workflow options; no legacy
    // argv or LegacyGrmOptions detour, and fields without a new-CLI option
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

namespace {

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

void run_reml_command(const cli::RemlCommand& command) {
    // The typed command maps straight onto the workflow options; no legacy
    // argv, no LegacyRemlOptions detour, and fields without a new-CLI option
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
    // argv, no LegacyRemlOptions detour. The mapping mirrors the legacy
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
    // argv, no LegacyMlmaOptions detour, and fields without a new-CLI option
    // keep the workflow defaults. The PLINK genotypes are required: the
    // shared loader applies the keep/remove/marker filters, and the workflow
    // constructs the GRM from them when no GRM input is given.
    LegacyInvocation invocation;
    apply_next_input(command.input_, command.runtime_, invocation.data_);

    // The parser validates every option value; the loader only needs the
    // autosome/chromosome interaction of the legacy validation.
    apply_next_autosome(invocation.data_);

    GenotypeData genotype_data(invocation.data_.autosome_num_, invocation.grm_.rm_high_ld_cutoff_,
                               invocation.data_.out_);
    read_bfile_genotypes(invocation, genotype_data);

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
    LegacyInvocation invocation;
    apply_next_input(command.input_, command.runtime_, invocation.data_);
    if (command.action_ == cli::LdAction::Blocks) {
        invocation.ld_.ld_ = true;
        invocation.ld_.ld_file_ = command.snplist_file_;
    }

    GenotypeData genotype_data(invocation.data_.autosome_num_, invocation.grm_.rm_high_ld_cutoff_,
                               invocation.data_.out_);
    if (command.action_ != cli::LdAction::ScoreRegion || command.score_file_.empty()) {
        read_next_genotypes(command.dosage_, invocation, genotype_data);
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
    LegacyInvocation invocation;
    apply_next_input(command.input_, command.runtime_, invocation.data_);
    GenotypeData genotype_data(invocation.data_.autosome_num_, invocation.grm_.rm_high_ld_cutoff_,
                               invocation.data_.out_);
    apply_next_autosome(invocation.data_);
    read_bfile_genotypes(invocation, genotype_data);

    GWASSimulationWorkflow::Options options;
    options.replicates_ = command.replicates_;
    options.qtl_file_ = command.causal_file_;
    options.case_count_ = command.case_count_;
    options.control_count_ = command.control_count_;
    options.heritability_ = command.heritability_;
    options.prevalence_ = command.prevalence_;
    options.seed_ = command.seed_set_ ? static_cast<int>(command.seed_) : invocation.simulation_.simu_seed_;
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
    if (v2_action || v2_make_bed) {
        Geno::process_data(geno_data_options(command));
        return;
    }

    LegacyInvocation invocation;
    apply_next_input(command.input_, command.runtime_, invocation.data_);
    apply_next_regions(command.region_, invocation.data_);
    GenotypeData genotype_data(invocation.data_.autosome_num_, invocation.grm_.rm_high_ld_cutoff_,
                               invocation.data_.out_);
    read_next_genotypes(command.dosage_, invocation, genotype_data);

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

void option(int option_num, char* option_str[]) {
    LegacyInvocation invocation = parse_legacy_invocation(option_num, option_str);
    validate_legacy_invocation(invocation);
    dispatch_legacy_invocation(invocation);
}
