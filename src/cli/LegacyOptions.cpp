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
#include "analysis/grm/GRMAlignment.h"
#include "analysis/grm/GRMConstructionWorkflow.h"
#include "analysis/grm/GRMConversion.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/grm/GRMPruning.h"
#include "analysis/grm/GRMWorkflow.h"
#include "analysis/simulation/GWASSimulationWorkflow.h"
#include "analysis/population/GeneticDistance.h"
#include "analysis/he/HEAnalysis.h"
#include "analysis/ld/LDWorkflow.h"
#include "analysis/fastbat/MBATWorkflow.h"
#include "analysis/mlma/MLMAWorkflow.h"
#include "analysis/pca/PCA.h"
#include "analysis/pca/PCAdjustWorkflow.h"
#include "analysis/pca/PCProjectWorkflow.h"
#include "analysis/population/PopulationWorkflow.h"
#include "analysis/fastbat/SBATWorkflow.h"
#include "analysis/reml/SNPBLUPWorkflow.h"
#include "analysis/reml/UnivariateREMLWorkflow.h"

#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"
#include "cli/OptionSpec.h"

#include "individual/GenotypeData.h"
#include "individual/formats/RawIllumina.h"

#include "infra/Logger.h"

#include <cstring>
#include <ostream>
#include <sstream>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

void option(int option_num, char* option_str[]) {
    int i = 0, j = 0;

    // OpenMP
    cli::LegacyGeneralOptions general;
    bool& thread_flag = general.threadFlag;
    int& thread_num = general.threadNum;

    // raw genotype data
    std::string& RG_fname_file = general.rawFilenameFile;
    std::string& RG_summary_file = general.rawSummaryFile;
    double& GC_cutoff = general.gcCutoff;

    // data management
    cli::LegacyDataOptions data;
    std::string& bfile = data.bfile;
    std::string& bfile2 = data.bfile2;
    std::string& bfile_list = data.bfileList;
    std::string& update_sex_file = data.updateSexFile;
    std::string& update_freq_file = data.updateFreqFile;
    std::string& update_refA_file = data.updateRefAFile;
    std::string& kp_indi_file = data.keepIndiFile;
    std::string& rm_indi_file = data.removeIndiFile;
    std::string& extract_snp_file = data.extractSnpFile;
    std::string& exclude_snp_file = data.excludeSnpFile;
    std::string& extract_snp_name = data.extractSnpName;
    std::string& exclude_snp_name = data.excludeSnpName;
    std::string& out = data.out;
    bool& make_bed_flag = data.makeBedFlag;
    bool& dose_mach_flag = data.doseMachFlag;
    bool& dose_mach_gz_flag = data.doseMachGzFlag;
    bool& dose_beagle_flag = data.doseBeagleFlag;
    bool& bfile2_flag = data.bfile2Flag;
    bool& out_freq_flag = data.outFreqFlag;
    bool& out_ssq_flag = data.outSsqFlag;
    bool& recode = data.recode;
    bool& recode_nomiss = data.recodeNomiss;
    bool& recode_std = data.recodeStd;
    bool& save_ram = data.saveRam;
    bool& autosome_flag = data.autosomeFlag;
    int& bfile_flag = data.bfileFlag;
    int& autosome_num = data.autosomeNum;
    int& extract_chr_start = data.extractChrStart;
    int& extract_chr_end = data.extractChrEnd;
    int& extract_region_chr = data.extractRegionChr;
    int& extract_region_bp = data.extractRegionBp;
    int& extract_region_wind = data.extractRegionWind;
    int& exclude_region_chr = data.excludeRegionChr;
    int& exclude_region_bp = data.excludeRegionBp;
    int& exclude_region_wind = data.extractRegionWind;
    std::string& dose_file = data.doseFile;
    std::string& dose_info_file = data.doseInfoFile;
    std::string& update_impRsq_file = data.updateImpRsqFile;
    double& maf = data.maf;
    double& max_maf = data.maxMaf;
    double& dose_Rsq_cutoff = data.doseRsqCutoff;
    std::vector<std::string>& multi_bfiles = data.multiBfiles;

    // GRM
    cli::LegacyGrmOptions grm;
    bool& ibc = grm.ibc;
    bool& ibc_all = grm.ibcAll;
    bool& grm_flag = grm.grmFlag;
    bool& grm_bin_flag = grm.grmBinFlag;
    bool& m_grm_flag = grm.mGrmFlag;
    bool& m_grm_bin_flag = grm.mGrmBinFlag;
    bool& make_grm_flag = grm.makeGrmFlag;
    bool& make_grm_inbred_flag = grm.makeGrmInbredFlag;
    bool& dominance_flag = grm.dominanceFlag;
    bool& make_grm_xchar_flag = grm.makeGrmXcharFlag;
    bool& grm_out_bin_flag = grm.grmOutBinFlag;
    bool& make_grm_f3_flag = grm.makeGrmF3Flag;
    bool& align_grm_flag = grm.alignGrmFlag;
    bool& pca_flag = grm.pcaFlag;
    double& grm_adj_fac = grm.grmAdjFac;
    double& grm_cutoff = grm.grmCutoff;
    double& rm_high_ld_cutoff = grm.rmHighLdCutoff;
    double& bK_threshold = grm.bKThreshold;
    int& dosage_compen = grm.dosageCompen;
    int& out_pc_num = grm.outPcNum;
    int& make_grm_mtd = grm.makeGrmMtd;
    std::string& grm_file = grm.grmFile;

    // population and projection
    cli::LegacyPopulationOptions population;
    bool& pcl_flag = population.pclFlag;
    bool& project_flag = population.projectFlag;
    std::string& paa_file = population.paaFile;
    std::string& pc_file = population.pcFile;
    std::string& project_file = population.projectFile;
    int& project_N = population.projectN;

    // LD
    cli::LegacyLdOptions ld;
    std::string& LD_file = ld.ldFile;
    std::string& ld_score_multi_file = ld.ldScoreMultiFile;
    bool& LD = ld.ld;
    bool& LD_search = ld.ldSearch;
    bool& LD_i = ld.ldI;
    bool& ld_score_flag = ld.ldScoreFlag;
    bool& ld_max_rsq_flag = ld.ldMaxRsqFlag;
    bool& ld_mean_rsq_seg_flag = ld.ldMeanRsqSegFlag;
    bool& ldscore_adj_flag = ld.ldscoreAdjFlag;
    int& LD_step = ld.ldStep;
    double& LD_wind = ld.ldWind;
    double& LD_sig = ld.ldSig;
    double& LD_prune_rsq = ld.ldPruneRsq;
    double& LD_rsq_cutoff = ld.ldRsqCutoff;
    double& LD_seg = ld.ldSeg;

    // initialize paramters for simulation based on real genotype data
    cli::LegacySimulationOptions simulation;
    bool& simu_qt_flag = simulation.simuQtFlag;
    bool& simu_cc = simulation.simuCc;
    bool& simu_emb_flag = simulation.simuEmbFlag;
    bool& simu_output_causal = simulation.simuOutputCausal;
    int& simu_rep = simulation.simuRep;
    int& simu_case_num = simulation.simuCaseNum;
    int& simu_control_num = simulation.simuControlNum;
    int& simu_eff_mod = simulation.simuEffMod;
    double& simu_h2 = simulation.simuH2;
    double& simu_K = simulation.simuK;
    double& simu_seed = simulation.simuSeed;
    std::string& simu_causal = simulation.simuCausal;

    // estimate genetic distance based on hapmap_data
    bool& hapmap_genet_dst = simulation.hapmapGenetDst;
    std::string& hapmap_genet_dst_file = simulation.hapmapGenetDstFile;

    // REML analysis
    cli::LegacyRemlOptions reml;
    bool& prevalence_flag = reml.prevalenceFlag;
    bool& reml_force_converge_flag = reml.remlForceConvergeFlag;
    bool& reml_no_converge_flag = reml.remlNoConvergeFlag;
    bool& reml_fixed_var_flag = reml.remlFixedVarFlag;
    int& mphen = reml.mphen;
    int& mphen2 = reml.mphen2;
    int& reml_mtd = reml.remlMtd;
    int& MaxIter = reml.maxIter;
    bool& reml_allow_constrain_run = reml.remlAllowConstrainRun;
    double& prevalence = reml.prevalence;
    double& prevalence2 = reml.prevalence2;
    bool& reml_flag = reml.remlFlag;
    bool& pred_rand_eff = reml.predRandEff;
    bool& est_fix_eff = reml.estFixEff;
    bool& est_fix_eff_var = reml.estFixEffVar;
    bool& blup_snp_flag = reml.blupSnpFlag;
    bool& no_constrain = reml.noConstrain;
    bool& reml_lrt_flag = reml.remlLrtFlag;
    bool& no_lrt = reml.noLrt;
    bool& bivar_reml_flag = reml.bivarRemlFlag;
    bool& ignore_Ce = reml.ignoreCe;
    bool& within_family = reml.withinFamily;
    bool& reml_bending = reml.remlBending;
    bool& HE_reg_flag = reml.heRegFlag;
    bool& reml_diag_one = reml.remlDiagOne;
    bool& bivar_no_constrain = reml.bivarNoConstrain;
    int& reml_diagV_adj = reml.remlDiagVAdj;
    double& reml_diag_mul = reml.remlDiagMul;
    int& reml_inv_method = reml.remlInvMethod;
    bool& cv_blup = reml.cvBlup;
    bool& HE_reg_bivar_flag = reml.heRegBivarFlag;
    std::string& weight_file = reml.weightFile;
    std::string& phen_file = reml.phenFile;
    std::string& qcovar_file = reml.qcovarFile;
    std::string& covar_file = reml.covarFile;
    std::string& qgxe_file = reml.qgxeFile;
    std::string& gxe_file = reml.gxeFile;
    std::string& blup_indi_file = reml.blupIndiFile;
    std::vector<double>& reml_priors = reml.remlPriors;
    std::vector<double>& reml_priors_var = reml.remlPriorsVar;
    std::vector<double>& fixed_rg_val = reml.fixedRgVal;
    std::vector<int>& reml_drop = reml.remlDrop;

    // Joint analysis of GWAS MA
    cli::LegacyCojoOptions cojo;
    std::string& massoc_file = cojo.massocFile;
    std::string& massoc_init_snplist = cojo.massocInitSnplist;
    std::string& massoc_cond_snplist = cojo.massocCondSnplist;
    int& massoc_wind = cojo.massocWind;
    int& massoc_top_SNPs = cojo.massocTopSNPs;
    int& massoc_mld_slct_alg = cojo.massocMldSlctAlg;
    double& massoc_p = cojo.massocP;
    double& massoc_collinear = cojo.massocCollinear;
    double& massoc_sblup_fac = cojo.massocSblupFac;
    double& massoc_gc_val = cojo.massocGcVal;
    bool& massoc_slct_flag = cojo.massocSlctFlag;
    bool& massoc_joint_flag = cojo.massocJointFlag;
    bool& massoc_sblup_flag = cojo.massocSblupFlag;
    bool& massoc_gc_flag = cojo.massocGcFlag;
    bool& massoc_actual_geno_flag = cojo.massocActualGenoFlag;
    double& massoc_out_pC_thresh = cojo.massocOutPThresh;

    // mixed linear model association
    cli::LegacyMlmaOptions mlma;
    bool& mlma_flag = mlma.mlmaFlag;
    bool& mlma_loco_flag = mlma.mlmaLocoFlag;
    bool& mlma_no_adj_covar = mlma.mlmaNoAdjCovar;
    std::string& subtract_grm_file = mlma.subtractGrmFile;

    // Fst
    bool& fst_flag = population.fstFlag;
    std::string& subpopu_file = population.subpopuFile;

    // fastBAT gene-based association test
    cli::LegacyBatOptions bat;
    bool& sbat_seg_flag = bat.sbatSegFlag;
    double& sbat_ld_cutoff = bat.sbatLdCutoff;
    bool& sbat_write_snpset = bat.sbatWriteSnpset;
    std::string& sbat_sAssoc_file = bat.sbatSAssocFile;
    std::string& sbat_gAnno_file = bat.sbatGAnnoFile;
    std::string& sbat_snpset_file = bat.sbatSnpsetFile;
    int& sbat_wind = bat.sbatWind;
    int& sbat_seg_size = bat.sbatSegSize;

    // mBAT gene-based association test
    double& mbat_svd_gamma = bat.mbatSvdGamma;
    bool& mbat_write_snpset = bat.mbatWriteSnpset;
    std::string& mbat_sAssoc_file = bat.mbatSAssocFile;
    std::string& mbat_gAnno_file = bat.mbatGAnnoFile;
    std::string& mbat_snpset_file = bat.mbatSnpsetFile;
    int& mbat_wind = bat.mbatWind;
    bool& mbat_print_all_p = bat.mbatPrintAllP;

    double freq_thresh = 0.2;

    // Adjustment for PC
    bool& gwas_data_flag = population.gwasDataFlag;
    bool& gwas_adj_pc_flag = population.gwasAdjPcFlag;
    int& pc_adj_wind_size = population.pcAdjWindSize;
    std::string& pcadjust_list_file = population.pcadjustListFile;

    int argc = option_num;
    std::vector<char*> argv(option_num + 2);
    for (i = 0; i < option_num; i++) argv[i] = option_str[i];
    argv[option_num] = const_cast<char*>("gcta");
    argv[option_num + 1] = const_cast<char*>("gcta");
    LOGGER << "Accepted options:" << std::endl;
    for (i = 1; i < argc; i++) {
        if (cli::legacyOptionRegistry().find(argv[i]) != nullptr) {
            const cli::ParseResult parsed = cli::parseCommandLine(
                cli::legacyOptionRegistry(), argc - i + 1, argv.data() + i - 1,
                cli::UnknownOptionPolicy::Stop);
            for (const cli::ParsedOption& parsedOption : parsed.options) {
                if (parsedOption.id >= static_cast<cli::OptionId>(
                                           cli::LegacyOptionId::FastBatLdCutoff)) {
                    applyLegacyBatOption(bat, general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::CojoFile)) {
                    applyLegacyCojoOption(cojo, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::Mlma)) {
                    applyLegacyMlmaOption(mlma, reml, general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::RemlBivar)) {
                    applyLegacyBivarRemlOption(reml, general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::HeReg)) {
                    applyLegacyRemlOption(reml, grm, general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::SimuQt)) {
                    applyLegacySimulationOption(simulation, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::Ld)) {
                    applyLegacyLdOption(ld, general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::Paa)) {
                    applyLegacyPopulationOption(population, grm, general,
                                                parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::Mgrm)) {
                    applyLegacyGrmOption(grm, general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::Bfile)) {
                    applyLegacyDataOption(data, general, parsedOption);
                } else {
                    applyLegacyGeneralOption(general, parsedOption);
                }
            }
            if (!parsed.unknownIndex.has_value()) break;
            i += static_cast<int>(*parsed.unknownIndex) - 2;
            continue;
        }
        if (strcmp(argv[i], "gcta") == 0) break;
        else {
            std::stringstream errmsg;
            errmsg << "\n  invalid option \"" << argv[i] << "\".\n";
            LOGGER.e(0, errmsg.str());
        }
    }
    // conflicted options
    LOGGER << std::endl;
    if (bfile2_flag && !bfile_flag) LOGGER.e(0, "the option --bfile2 should always go with the option --bfile.");
    if (bfile_flag && grm_cutoff > -1.0) LOGGER.e(0, "the --grm-cutoff option is invalid when used in combination with the --bfile option.");
    if (m_grm_flag) {
        if (grm_flag) {
            grm_flag = false;
            LOGGER << "Warning: --grm option suppressed by the --mgrm option." << std::endl;
        }
        if (grm_cutoff > -1.0) {
            grm_cutoff = -2.0;
            LOGGER << "Warning: --grm-cutoff option suppressed by the --mgrm option." << std::endl;
        }
    }
    if (pca_flag) {
        if (grm_adj_fac > -1.0) {
            grm_adj_fac = -2.0;
            LOGGER << "Warning: --grm-adj option suppressed by the --pca option." << std::endl;
        } else if (dosage_compen > -1) {
            grm_adj_fac = -2;
            LOGGER << "Warning: --dosage-compen option suppressed by the --pca option." << std::endl;
        }
    }
    if (!gxe_file.empty() && !grm_flag && !m_grm_flag) {
        LOGGER << "Warning: --gxe option is ignored because there is no --grm or --mgrm option specified." << std::endl;
        gxe_file = "";
    }
    if (pred_rand_eff && !grm_flag && !m_grm_flag) {
        LOGGER << "Warning: --reml-pred-rand option is ignored because there is no --grm or --mgrm option specified." << std::endl;
        pred_rand_eff = false;
    }
    if (cv_blup && !grm_flag && !m_grm_flag) {
        LOGGER << "Warning: --cvblup option is ignored because there is no --grm or --mgrm option specified." << std::endl;
        cv_blup = false;
    }
    if (cv_blup && pred_rand_eff) {
        LOGGER << "Warning: --reml-pred-rand options is ignored because --cvblup does more than this option" << std::endl;
        pred_rand_eff = false;
    }

    if (dosage_compen > -1 && update_sex_file.empty()) LOGGER.e(0, "you need to specify the sex information for the individuals by the option --update-sex because of the use of the –dc option.");
    if (bfile2_flag && update_freq_file.empty()) LOGGER.e(0, "you need to update the allele frequency by the option --update-freq because there are two datasets.");
    if ((dose_beagle_flag || dose_mach_flag || dose_mach_gz_flag) && dominance_flag) LOGGER.e(0, "unable to calculate the GRM for dominance effect using imputed dosage data.");
    if (make_grm_xchar_flag && dominance_flag) LOGGER.e(0, "unable to calculate the GRM for dominance effect for the X chromosome.");
    if (mlma_flag || mlma_loco_flag) {
        if (!gxe_file.empty()) LOGGER << "Warning: the option --gxe option is disabled in this analysis." << std::endl;
        if (!update_sex_file.empty()) LOGGER << "Warning: the option --update-sex option is disabled in this analysis." << std::endl;
        if (grm_adj_fac > -1.0) LOGGER << "Warning: the option --grm-adj option is disabled in this analysis." << std::endl;
        if (dosage_compen > -1.0) LOGGER << "Warning: the option --dc option is disabled in this analysis." << std::endl;
        if (est_fix_eff) LOGGER << "Warning: the option --reml-est-fix option is disabled in this analysis." << std::endl;
        if (est_fix_eff_var) LOGGER << "Warning: the option --reml-est-fix-varcov option is disabled in this analysis." << std::endl;
        if (pred_rand_eff) LOGGER << "Warning: the option --reml-pred-rand option is disabled in this analysis." << std::endl;
        if (cv_blup) LOGGER << "Warning: the option --cvblup option is disabled in this analysis." << std::endl;
        if (reml_lrt_flag) LOGGER << "Warning: the option --reml-lrt option is disabled in this analysis." << std::endl;
    }
    if (bivar_reml_flag && prevalence_flag) LOGGER.e(0, "--prevalence option is not compatible with --reml-bivar option. Please check the --reml-bivar-prevalence option!");

    if (pcl_flag && gwas_data_flag) {
        pcl_flag = false;
        gwas_adj_pc_flag = true;
        thread_flag = false;
    }
    // OpenMP
    if (thread_flag) {
        if (thread_num == 1) LOGGER << "Note: This is a multi-thread program. You could specify the number of threads by the --thread-num option to speed up the computation if there are multiple processors in your machine." << std::endl;
        else LOGGER << "Note: the program will be running on " << thread_num << " threads." << std::endl;
    }

    // set autosome
    if (autosome_flag) {
        if (extract_chr_start == extract_chr_end && extract_chr_start != 0) {
            LOGGER << "Warning: --autosome option omitted. You have specified the chromosome to analysis." << std::endl;
        } else {
            extract_chr_start = 1;
            extract_chr_end = autosome_num;
        }
    }
    if (make_grm_xchar_flag) extract_chr_start = extract_chr_end = (autosome_num + 1);

    // Implement
    LOGGER << std::endl;
    if (!RG_fname_file.empty()) {
        if (RG_summary_file.empty()) LOGGER.e(0, "please input the summary information for the raw data files by the option --raw-summary.");
        RawIllumina::convert(RG_summary_file, RG_fname_file, GC_cutoff, out);
        return;
    }
    if (bfile_flag && hapmap_genet_dst) {
        std::vector<GeneticDistance::Marker> markers = GeneticDistance::readPlinkBim(bfile + ".bim");
        GeneticDistance::writeHapMap(hapmap_genet_dst_file, autosome_num, markers, out);
        return;
    }
    const bool grm_terminal = !bfile_flag &&
                              !(dose_beagle_flag || dose_mach_flag || dose_mach_gz_flag) &&
                              !HE_reg_flag && !HE_reg_bivar_flag && !reml_flag && !bivar_reml_flag &&
                              (grm_flag || m_grm_flag);
    const bool pure_grm_pca = grm_terminal && pca_flag && grm_flag && !m_grm_flag &&
                              kp_indi_file.empty() && rm_indi_file.empty() && !(grm_cutoff > -1.0);
    if (pure_grm_pca) {
        GRMMerge::Samples samples;
        GRMMerge::readIds(grm_file, true, samples);
        DenseGRM::MatrixData matrix_data = DenseGRM::read(
            grm_file, static_cast<int>(samples.keep.size()),
            grm_bin_flag || m_grm_bin_flag, true, false);
        matrix_data.counts.resize(0, 0);
        PCA::write(matrix_data.matrix, samples.familyIds, samples.individualIds,
                   samples.keep, out, out_pc_num);
        return;
    }
    const bool pure_grm_merge = grm_terminal && !pca_flag && make_grm_flag && m_grm_flag &&
                                kp_indi_file.empty() && rm_indi_file.empty() && update_sex_file.empty() &&
                                !(grm_cutoff > -1.0) && !(grm_adj_fac > -1.0) && !(dosage_compen > -1);
    if (pure_grm_merge) {
        GRMMerge::merge(grm_file, grm_bin_flag || m_grm_bin_flag, out, grm_out_bin_flag);
        return;
    }
    const bool pure_single_grm = grm_terminal && grm_flag && !m_grm_flag && !pca_flag &&
                                 make_grm_flag && !align_grm_flag && !(bK_threshold > -1) &&
                                 kp_indi_file.empty() && rm_indi_file.empty() && update_sex_file.empty() &&
                                 !(grm_cutoff > -1.0) && !(grm_adj_fac > -1.0) && !(dosage_compen > -1);
    if (pure_single_grm) {
        GRMConversion::convert(grm_file, grm_bin_flag || m_grm_bin_flag, out, grm_out_bin_flag);
        return;
    }
    const bool pure_grm_bk = grm_terminal && grm_flag && !m_grm_flag && !pca_flag &&
                             !make_grm_flag && !align_grm_flag && bK_threshold > -1 &&
                             kp_indi_file.empty() && rm_indi_file.empty();
    if (pure_grm_bk) {
        GRMMerge::Samples samples;
        const GRMMerge::IdFile ids = GRMMerge::readIds(grm_file, true, samples);
        DenseGRM::MatrixData matrix_data = DenseGRM::read(
            grm_file, static_cast<int>(ids.ids.size()),
            grm_bin_flag || m_grm_bin_flag, false, false);
        GRMPruning::apply(matrix_data.matrix, matrix_data.counts, samples.keep, bK_threshold, false);
        const DenseGRM::Output output{matrix_data.matrix, matrix_data.counts,
                                      samples.familyIds, samples.individualIds, samples.keep};
        DenseGRM::write(output, out, grm_out_bin_flag);
        return;
    }
    if (grm_terminal && !pca_flag && !make_grm_flag && align_grm_flag) {
        GRMAlignment::align(grm_file, grm_bin_flag || m_grm_bin_flag);
        return;
    }
    auto* pter_gcta = new GenotypeData(autosome_num, rm_high_ld_cutoff, out);
    if (grm_bin_flag || m_grm_bin_flag) pter_gcta->enable_grm_bin_flag();
    auto ldOptions = [&]() {
        LDWorkflow::Options options;
        options.step = LD_step;
        options.windowSize = LD_wind;
        options.alpha = LD_sig;
        options.includeQ = LD_i;
        options.saveRam = save_ram;
        options.rsqCutoff = LD_rsq_cutoff;
        options.dominance = dominance_flag;
        options.multiSetFile = ld_score_multi_file;
        options.regionFile = LD_file;
        options.segmentSize = LD_seg;
        options.pruningCutoff = LD_prune_rsq;
        options.adjustLdScore = ldscore_adj_flag;
        return options;
    };
    auto runLd = [&](LDWorkflow::Operation operation) {
        LDWorkflow::Options options = ldOptions();
        options.operation = operation;
        LDWorkflow workflow(std::move(*pter_gcta), options);
        workflow.run();
    };
    auto populationOptions = [&](PopulationWorkflow::Operation operation) {
        PopulationWorkflow::Options options;
        options.operation = operation;
        options.ancestralAlleleFile = paa_file;
        options.includeAll = ibc_all;
        options.subpopulationFile = subpopu_file;
        return options;
    };
    auto runPopulation = [&](PopulationWorkflow::Operation operation) {
        PopulationWorkflow workflow(std::move(*pter_gcta), populationOptions(operation));
        workflow.run();
    };
    auto grmConstructionOptions = [&]() {
        GRMConstructionWorkflow::Options options;
        options.dominance = dominance_flag;
        options.xchr = make_grm_xchar_flag;
        options.inbred = make_grm_inbred_flag;
        options.outputBinary = grm_out_bin_flag;
        options.method = make_grm_mtd;
        options.associationOnly = false;
        options.diagonalF3 = make_grm_f3_flag;
        options.subpopulationFile = subpopu_file;
        return options;
    };
    auto runGrmConstruction = [&]() {
        GRMConstructionWorkflow workflow(std::move(*pter_gcta), grmConstructionOptions());
        workflow.run();
    };
    auto pcProjectOptions = [&](PCProjectWorkflow::Operation operation) {
        PCProjectWorkflow::Options options;
        options.operation = operation;
        options.pcFile = pc_file;
        options.projectFile = project_file;
        options.projectN = project_N;
        return options;
    };
    auto runPcProject = [&](PCProjectWorkflow::Operation operation) {
        PCProjectWorkflow workflow(std::move(*pter_gcta), pcProjectOptions(operation));
        workflow.run();
    };
    auto runSnpBlup = [&](SNPBLUPWorkflow::Operation operation) {
        SNPBLUPWorkflow::Options options;
        options.operation = operation;
        SNPBLUPWorkflow workflow(std::move(*pter_gcta), options);
        workflow.run();
    };
    auto cojoOptions = [&]() {
        COJOWorkflow::Options options;
        options.summaryFile = massoc_file;
        options.windowSize = massoc_wind;
        options.collinearity = massoc_collinear;
        options.genomicControl = massoc_gc_flag;
        options.genomicControlValue = massoc_gc_val;
        options.actualGenotypes = massoc_actual_geno_flag;
        options.frequencyThreshold = freq_thresh;
        return options;
    };
    auto runCojo = [&](COJOWorkflow::Options options) {
        COJOWorkflow workflow(std::move(*pter_gcta), std::move(options));
        workflow.run();
    };
    auto runSbat = [&](SBATWorkflow::Operation operation) {
        SBATWorkflow::Options options;
        options.operation = operation;
        options.summaryFile = sbat_sAssoc_file;
        options.geneAnnotationFile = sbat_gAnno_file;
        options.snpsetFile = sbat_snpset_file;
        options.windowSize = sbat_wind;
        options.segmentSize = sbat_seg_size;
        options.ldCutoff = sbat_ld_cutoff;
        options.writeSnpset = sbat_write_snpset;
        options.genomicControl = massoc_gc_flag;
        options.genomicControlValue = massoc_gc_val;
        options.frequencyThreshold = freq_thresh;
        SBATWorkflow workflow(std::move(*pter_gcta), options);
        workflow.run();
    };
    auto runMbat = [&](MBATWorkflow::Operation operation) {
        MBATWorkflow::Options options;
        options.operation = operation;
        options.summaryFile = mbat_sAssoc_file;
        options.geneAnnotationFile = mbat_gAnno_file;
        options.snpsetFile = mbat_snpset_file;
        options.windowSize = mbat_wind;
        options.svdGamma = mbat_svd_gamma;
        options.ldCutoff = sbat_ld_cutoff;
        options.writeSnpset = mbat_write_snpset;
        options.printAllP = mbat_print_all_p;
        options.genomicControl = massoc_gc_flag;
        options.genomicControlValue = massoc_gc_val;
        options.frequencyThreshold = freq_thresh;
        MBATWorkflow workflow(std::move(*pter_gcta), options);
        workflow.run();
    };
    auto simulationOptions = [&]() {
        GWASSimulationWorkflow::Options options;
        options.replicates = simu_rep;
        options.qtlFile = simu_causal;
        options.caseCount = simu_case_num;
        options.controlCount = simu_control_num;
        options.heritability = simu_h2;
        options.prevalence = simu_K;
        options.seed = simu_seed;
        options.outputCausal = simu_output_causal;
        options.emBayesB = simu_emb_flag;
        options.effectModel = simu_eff_mod;
        return options;
    };
    auto runSimulation = [&]() {
        GWASSimulationWorkflow workflow(std::move(*pter_gcta), simulationOptions());
        workflow.run();
    };
    auto mlmaOptions = [&]() {
        MLMAWorkflow::Options options;
        options.grmFile = grm_file;
        options.multiGrm = m_grm_flag;
        options.subtractGrmFile = subtract_grm_file;
        options.inputBinary = grm_bin_flag || m_grm_bin_flag;
        options.phenotypeFile = phen_file;
        options.quantitativeCovariateFile = qcovar_file;
        options.covariateFile = covar_file;
        options.selectedTrait = mphen;
        options.maxIterations = MaxIter;
        options.priorProportions = reml_priors;
        options.priorVariances = reml_priors_var;
        options.noConstraint = no_constrain;
        options.withinFamily = within_family;
        options.inbred = make_grm_inbred_flag;
        options.noAdjustCovariates = mlma_no_adj_covar;
        options.remlMethod = reml_mtd;
        options.inversion.method = reml_inv_method;
        options.inversion.diagonalAdjustment = reml_diagV_adj;
        options.inversion.diagonalMultiplier = reml_diag_mul;
        options.fixedVariance = reml_fixed_var_flag;
        options.forceConverge = reml_force_converge_flag;
        options.noConverge = reml_no_converge_flag;
        options.allowConstrainedRun = reml_allow_constrain_run;
        return options;
    };
    auto runMlma = [&]() {
        MLMAWorkflow workflow(std::move(*pter_gcta), mlmaOptions());
        workflow.run();
    };
    auto runMlmaLoco = [&]() {
        MLMAWorkflow workflow(std::move(*pter_gcta), mlmaOptions());
        workflow.runLoco();
    };
    if (bfile_flag) {
        if (bfile2_flag) {
            LOGGER << "There are two datasets specified (in PLINK binary PED format).\nReading dataset 1 ..." << std::endl;
            if (update_freq_file.empty()) LOGGER.e(0, "since there are two datasets, you should update the allele frequencies calculated from the combined dataset.");
        }
        // Read the list, if there are multiple bfiles
        if (bfile_flag == 2) multi_bfiles = pter_gcta->read_bfile_list(bfile_list);
        // Start to read the genotypes
        if (bfile_flag == 1) pter_gcta->read_famfile(bfile + ".fam");
        else pter_gcta->read_multi_famfiles(multi_bfiles);
        if (!kp_indi_file.empty()) pter_gcta->keep_indi(kp_indi_file);
        if (!rm_indi_file.empty()) pter_gcta->remove_indi(rm_indi_file);
        if (!update_sex_file.empty()) pter_gcta->update_sex(update_sex_file);
        if (!blup_indi_file.empty()) pter_gcta->read_indi_blup(blup_indi_file);
        if (bfile_flag == 1) pter_gcta->read_bimfile(bfile + ".bim");
        else pter_gcta->read_multi_bimfiles(multi_bfiles);
        if (!extract_snp_file.empty()) pter_gcta->extract_snp(extract_snp_file);
        if (extract_chr_start > 0) pter_gcta->extract_chr(extract_chr_start, extract_chr_end);
        if (extract_region_chr > 0) pter_gcta->extract_region_bp(extract_region_chr, extract_region_bp, extract_region_wind);
        if (!extract_snp_name.empty()) {
            if (extract_region_wind > 0) pter_gcta->extract_region_snp(extract_snp_name, extract_region_wind);
            else pter_gcta->extract_single_snp(extract_snp_name);
        }
        if (!exclude_snp_file.empty()) pter_gcta->exclude_snp(exclude_snp_file);
        if (exclude_region_chr > 0) pter_gcta->exclude_region_bp(exclude_region_chr, exclude_region_bp, exclude_region_wind);
        if (!exclude_snp_name.empty()) {
            if (exclude_region_wind > 0) pter_gcta->exclude_region_snp(exclude_snp_name, exclude_region_wind);
            else pter_gcta->exclude_single_snp(exclude_snp_name);
        }
        if (!update_refA_file.empty()) pter_gcta->update_ref_A(update_refA_file);
        if (LD) pter_gcta->read_LD_target_SNPs(LD_file);
        if (bfile_flag == 1) pter_gcta->read_bedfile(bfile + ".bed");
        else pter_gcta->read_multi_bedfiles(multi_bfiles);

        if (!update_impRsq_file.empty()) pter_gcta->update_impRsq(update_impRsq_file);
        if (!update_freq_file.empty()) pter_gcta->update_freq(update_freq_file);
        if (dose_Rsq_cutoff > 0.0) pter_gcta->filter_impRsq(dose_Rsq_cutoff);
        if (maf > 0) pter_gcta->filter_snp_maf(maf);
        if (max_maf > 0.0) pter_gcta->filter_snp_max_maf(max_maf);
        if (out_freq_flag) pter_gcta->save_freq(out_ssq_flag);
        else if (!paa_file.empty()) runPopulation(PopulationWorkflow::Operation::Paa);
        else if (ibc) runPopulation(PopulationWorkflow::Operation::Ibc);
        else if (make_grm_flag) runGrmConstruction();
        else if (recode || recode_nomiss || recode_std) pter_gcta->save_XMat(recode_nomiss, recode_std);
        else if (LD) runLd(LDWorkflow::Operation::Blocks);
        else if (LD_prune_rsq > -1.0) runLd(LDWorkflow::Operation::Prune);
        else if (ld_score_flag) {
            if (ld_score_multi_file.empty()) runLd(LDWorkflow::Operation::MeanRsq);
            else runLd(LDWorkflow::Operation::MultiSet);
        } else if (ld_mean_rsq_seg_flag) runLd(LDWorkflow::Operation::Region);
        else if (ld_max_rsq_flag) runLd(LDWorkflow::Operation::MaxRsq);
        else if (blup_snp_flag) runSnpBlup(SNPBLUPWorkflow::Operation::HardCalls);
        else if (mlma_flag) runMlma();
        else if (mlma_loco_flag) runMlmaLoco();
        else if (massoc_slct_flag | massoc_joint_flag) {
            COJOWorkflow::Options options = cojoOptions();
            options.operation = COJOWorkflow::Operation::Select;
            options.pCutoff = massoc_p;
            options.topSnps = massoc_top_SNPs;
            options.jointOnly = massoc_joint_flag;
            options.selectionAlgorithm = massoc_mld_slct_alg;
            options.conditionalOutputThreshold = massoc_out_pC_thresh;
            runCojo(options);
        } else if (!massoc_cond_snplist.empty()) {
            COJOWorkflow::Options options = cojoOptions();
            options.operation = COJOWorkflow::Operation::Conditional;
            options.givenSnplistFile = massoc_cond_snplist;
            options.conditionalOutputThreshold = massoc_out_pC_thresh;
            runCojo(options);
        } else if (massoc_sblup_flag) {
            COJOWorkflow::Options options = cojoOptions();
            options.operation = COJOWorkflow::Operation::Sblup;
            options.sblupLambda = massoc_sblup_fac;
            runCojo(options);
        }

        else if (simu_qt_flag || simu_cc) runSimulation();
        else if (make_bed_flag) pter_gcta->save_plink();
        else if (fst_flag) runPopulation(PopulationWorkflow::Operation::Fst);
        else if (!sbat_sAssoc_file.empty()) {
            if (!sbat_gAnno_file.empty()) runSbat(SBATWorkflow::Operation::Gene);
            else if (!sbat_snpset_file.empty()) runSbat(SBATWorkflow::Operation::Set);
            else if (sbat_seg_flag) runSbat(SBATWorkflow::Operation::Segment);
        } else if (!mbat_sAssoc_file.empty()) {
            if (!mbat_gAnno_file.empty()) runMbat(MBATWorkflow::Operation::Gene);
            else if (!mbat_snpset_file.empty()) runMbat(MBATWorkflow::Operation::Set);
        } else if (gwas_adj_pc_flag) {
            pcl_flag = false;
            PCAdjustWorkflow::Options options;
            options.listFile = pcadjust_list_file;
            options.pcFile = pc_file;
            options.frequencyThreshold = freq_thresh;
            options.windowSize = pc_adj_wind_size;
            PCAdjustWorkflow workflow(std::move(*pter_gcta), options);
            workflow.run();
        } else if (pcl_flag) runPcProject(PCProjectWorkflow::Operation::PcLoading);
        else if (project_flag) runPcProject(PCProjectWorkflow::Operation::Project);
    } else if (dose_beagle_flag || dose_mach_flag || dose_mach_gz_flag) {
        if (massoc_slct_flag | massoc_joint_flag | !massoc_cond_snplist.empty()) LOGGER.e(0, "the --dosage option can't be used in combination with the --cojo options.");
        if (dose_mach_flag) pter_gcta->read_imp_info_mach(dose_info_file);
        else if (dose_mach_gz_flag) pter_gcta->read_imp_info_mach_gz(dose_info_file);
        else if (dose_beagle_flag) pter_gcta->read_imp_info_beagle(dose_info_file);
        if (!extract_snp_file.empty()) pter_gcta->extract_snp(extract_snp_file);
        if (!exclude_snp_file.empty()) pter_gcta->exclude_snp(exclude_snp_file);
        if (!extract_snp_name.empty()) pter_gcta->extract_single_snp(extract_snp_name);
        if (!exclude_snp_name.empty()) pter_gcta->exclude_single_snp(exclude_snp_name);
        if (extract_chr_start > 0) LOGGER << "Warning: the option --chr, --autosome or --nonautosome is inactive for dosage data." << std::endl;
        if (!update_refA_file.empty()) pter_gcta->update_ref_A(update_refA_file);
        if (dose_mach_flag) pter_gcta->read_imp_dose_mach(dose_file, kp_indi_file, rm_indi_file, blup_indi_file);
        else if (dose_mach_gz_flag) pter_gcta->read_imp_dose_mach_gz(dose_file, kp_indi_file, rm_indi_file, blup_indi_file);
        else if (dose_beagle_flag) pter_gcta->read_imp_dose_beagle(dose_file, kp_indi_file, rm_indi_file, blup_indi_file);
        if (!update_sex_file.empty()) pter_gcta->update_sex(update_sex_file);
        if (!update_impRsq_file.empty()) pter_gcta->update_impRsq(update_impRsq_file);
        if (!update_freq_file.empty()) pter_gcta->update_freq(update_freq_file);
        if (dose_Rsq_cutoff > 0.0) pter_gcta->filter_impRsq(dose_Rsq_cutoff);
        if (maf > 0.0) pter_gcta->filter_snp_maf(maf);
        if (max_maf > 0.0) pter_gcta->filter_snp_max_maf(max_maf);
        if (out_freq_flag) pter_gcta->save_freq(out_ssq_flag);
        else if (make_grm_flag) runGrmConstruction();
        else if (recode || recode_nomiss || recode_std) pter_gcta->save_XMat(recode_nomiss, recode_std);
        else if (LD_prune_rsq > -1.0) runLd(LDWorkflow::Operation::Prune);
        else if (ld_score_flag) {
            if (ld_score_multi_file.empty()) runLd(LDWorkflow::Operation::MeanRsq);
            else runLd(LDWorkflow::Operation::MultiSet);
        } else if (ld_max_rsq_flag) runLd(LDWorkflow::Operation::MaxRsq);
        else if (blup_snp_flag) runSnpBlup(SNPBLUPWorkflow::Operation::Dosage);
        else if (massoc_sblup_flag) {
            COJOWorkflow::Options options = cojoOptions();
            options.operation = COJOWorkflow::Operation::Sblup;
            options.sblupLambda = massoc_sblup_fac;
            runCojo(options);
        } else if (simu_qt_flag || simu_cc) runSimulation();
        else if (make_bed_flag) pter_gcta->save_plink();
        else if (fst_flag) runPopulation(PopulationWorkflow::Operation::Fst);
        else if (mlma_flag) runMlma();
        else if (mlma_loco_flag) runMlmaLoco();
    } else if (HE_reg_flag) {
        HEAnalysis::Options options;
        options.grmFile = grm_file;
        options.multiGrm = m_grm_flag;
        options.phenotypeFile = phen_file;
        options.keepFile = kp_indi_file;
        options.removeFile = rm_indi_file;
        options.selectedTrait = mphen;
        options.outputPrefix = out;
        HEAnalysis::runUnivariate(options);
    } else if (HE_reg_bivar_flag) {
        HEAnalysis::Options options;
        options.grmFile = grm_file;
        options.multiGrm = m_grm_flag;
        options.phenotypeFile = phen_file;
        options.keepFile = kp_indi_file;
        options.removeFile = rm_indi_file;
        options.selectedTrait = mphen;
        options.secondTrait = mphen2;
        options.outputPrefix = out;
        HEAnalysis::runBivariate(options);
    } else if ((reml_flag || bivar_reml_flag) && phen_file.empty()) LOGGER.e(0, "\n a phenotype file is required for reml analysis.\n");
    else if (bivar_reml_flag) {
        BivariateREMLWorkflow::Options options;
        options.grmFile = grm_file;
        options.multiGrm = m_grm_flag;
        options.inputBinary = grm_bin_flag || m_grm_bin_flag;
        options.phenotypeFile = phen_file;
        options.selectedTrait = mphen;
        options.secondTrait = mphen2;
        options.quantitativeCovariateFile = qcovar_file;
        options.covariateFile = covar_file;
        options.keepFile = kp_indi_file;
        options.removeFile = rm_indi_file;
        options.sexFile = update_sex_file;
        options.cutoff = grm_cutoff;
        options.adjustmentFactor = grm_adj_fac;
        options.dosageCompensation = dosage_compen;
        options.predictRandomEffects = pred_rand_eff;
        options.estimateFixedEffects = est_fix_eff;
        options.estimateFixedEffectVariance = est_fix_eff_var;
        options.remlMethod = reml_mtd;
        options.maxIterations = MaxIter;
        options.inversion.method = reml_inv_method;
        options.inversion.diagonalAdjustment = reml_diagV_adj;
        options.inversion.diagonalMultiplier = reml_diag_mul;
        options.priorProportions = reml_priors;
        options.priorVariances = reml_priors_var;
        options.prevalence = prevalence;
        options.secondPrevalence = prevalence2;
        options.noConstraint = no_constrain;
        options.ignoreResidualCovariance = ignore_Ce;
        options.fixedCorrelationValues = fixed_rg_val;
        options.noCorrelationConstraint = bivar_no_constrain;
        options.fixedVariance = reml_fixed_var_flag;
        options.forceConverge = reml_force_converge_flag;
        options.noConverge = reml_no_converge_flag;
        options.allowConstrainedRun = reml_allow_constrain_run;
        options.crossValidation = cv_blup;
        options.outputPrefix = out;
        BivariateREMLWorkflow::run(options);
    } else if (reml_flag) {
        UnivariateREMLWorkflow::Options options;
        options.grmFile = grm_file;
        options.multiGrm = m_grm_flag;
        options.inputBinary = grm_bin_flag || m_grm_bin_flag;
        options.phenotypeFile = phen_file;
        options.selectedTrait = mphen;
        options.quantitativeCovariateFile = qcovar_file;
        options.covariateFile = covar_file;
        options.quantitativeEnvironmentFile = qgxe_file;
        options.environmentFile = gxe_file;
        options.keepFile = kp_indi_file;
        options.removeFile = rm_indi_file;
        options.sexFile = update_sex_file;
        options.weightFile = weight_file;
        options.cutoff = grm_cutoff;
        options.adjustmentFactor = grm_adj_fac;
        options.dosageCompensation = dosage_compen;
        options.predictRandomEffects = pred_rand_eff;
        options.estimateFixedEffects = est_fix_eff;
        options.estimateFixedEffectVariance = est_fix_eff_var;
        options.remlMethod = reml_mtd;
        options.maxIterations = MaxIter;
        options.inversion.method = reml_inv_method;
        options.inversion.diagonalAdjustment = reml_diagV_adj;
        options.inversion.diagonalMultiplier = reml_diag_mul;
        options.priorProportions = reml_priors;
        options.priorVariances = reml_priors_var;
        options.reducedComponentDrop = reml_drop;
        options.noLikelihoodRatioTest = no_lrt;
        options.prevalence = prevalence;
        options.noConstraint = no_constrain;
        options.associationOnly = mlma_flag;
        options.withinFamily = within_family;
        options.bending = reml_bending;
        options.unitDiagonal = reml_diag_one;
        options.fixedVariance = reml_fixed_var_flag;
        options.forceConverge = reml_force_converge_flag;
        options.noConverge = reml_no_converge_flag;
        options.allowConstrainedRun = reml_allow_constrain_run;
        options.crossValidation = cv_blup;
        options.outputPrefix = out;
        UnivariateREMLWorkflow::run(options);
    } else if (grm_flag || m_grm_flag) {
        if (pca_flag || make_grm_flag || bK_threshold > -1) {
            GRMWorkflow::Options grm_options;
            grm_options.grmFile = grm_file;
            grm_options.multiGrm = m_grm_flag;
            grm_options.keepFile = kp_indi_file;
            grm_options.removeFile = rm_indi_file;
            grm_options.inputBinary = grm_bin_flag || m_grm_bin_flag;
            grm_options.outputBinary = grm_out_bin_flag;
            grm_options.outputPrefix = out;
            if (pca_flag) {
                grm_options.operation = GRMWorkflow::Operation::PCA;
                grm_options.cutoff = grm_cutoff;
                grm_options.pcCount = out_pc_num;
            } else if (make_grm_flag) {
                grm_options.sexFile = update_sex_file;
                grm_options.cutoff = grm_cutoff;
                grm_options.adjustmentFactor = grm_adj_fac;
                grm_options.dosageCompensation = dosage_compen;
            } else {
                grm_options.operation = GRMWorkflow::Operation::PruneBigK;
                grm_options.bigKThreshold = bK_threshold;
            }
            GRMWorkflow::run(grm_options);
        }
    } else if (ld_mean_rsq_seg_flag) runLd(LDWorkflow::Operation::Region);
    else LOGGER.e(0, "no analysis has been launched by the option(s).\n");

    delete pter_gcta;
}
