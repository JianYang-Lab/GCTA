#pragma once

#include "cli/OptionParser.h"
#include "cli/OptionSpec.h"

#include <cmath>
#include <cmath>
#include <string>
#include <vector>

namespace cli {

enum class LegacyOptionId {
    ThreadNum,
    Threads,
    RawFiles,
    RawSummary,
    GenCall,
    Bfile,
    Mbfile,
    MakeBed,
    Bfile2,
    DosageMach,
    DosageMachGz,
    DosageBeagle,
    ImputRsq,
    UpdateImputRsq,
    UpdateFreq,
    UpdateRefAllele,
    Keep,
    Remove,
    UpdateSex,
    Chr,
    AutosomeNum,
    Autosome,
    Extract,
    Exclude,
    ExtractSnp,
    ExcludeSnp,
    ExtractRegionSnp,
    ExcludeRegionSnp,
    ExtractRegionBp,
    ExcludeRegionBp,
    Maf,
    MaxMaf,
    Out,
    FreqV1,
    Freq,
    Ssq,
    Recode,
    RecodeNomiss,
    RecodeStd,
    SaveRam,
    Mgrm,
    MgrmBin,
    MgrmGz,
    Grm,
    GrmBin,
    GrmGz,
    RmHighLd,
    MakeGrm,
    MakeGrmV1,
    MakeGrmBin,
    MakeGrmGz,
    MakeGrmAlg,
    MakeGrmF3,
    MakeGrmDV1,
    MakeGrmDBin,
    MakeGrmDGz,
    Dominance,
    MakeGrmXchr,
    MakeGrmXchrBin,
    MakeGrmXchrGz,
    MakeGrmInbred,
    MakeGrmInbredBin,
    MakeGrmInbredGz,
    GrmAdj,
    Dc,
    GrmCutoff,
    GrmCutoffV1,
    MakeBK,
    Pca,
    GrmAlign,
    Paa,
    Ibc,
    IbcAll,
    PcLoading,
    ProjectLoading,
    GwasAdjPc,
    GwasAdjPcWind,
    Fst,
    SubPopu,
    Ld,
    LdStep,
    LdWind,
    LdPruningWind,
    MakeGrmWtWind,
    LdSig,
    LdI,
    LdPruning,
    LdScore,
    LdScoreAdj,
    LdScoreMulti,
    LdRsqCutoff,
    LdMaxRsq,
    LdScoreRegion,
    LdFile,
    SimuQt,
    SimuCc,
    SimuRep,
    SimuHsq,
    SimuK,
    SimuCausalLoci,
    SimuEmbayesb,
    SimuOuputCausal,
    SimuSeed,
    SimuEffMod,
    HapmapGenetDst,
    HeReg,
    HeRegBivar,
    Reml,
    Prevalence,
    RemlPredRand,
    CvBlup,
    RemlEstFix,
    RemlEstFixVarcov,
    RemlAlg,
    RemlNoConstrain,
    RemlPriors,
    RemlPriorsVar,
    RemlFixedVar,
    RemlNoLrt,
    RemlLrt,
    RemlMaxit,
    RemlBendV,
    RemlForceConverge,
    RemlAllowNoConverge,
    RemlBending,
    RemlAmzvc,
    RemlDiagOne,
    RemlDiagVAdj,
    RemlDiagMul,
    RemlInvMtd,
    Pheno,
    Mpheno,
    Qcovar,
    Covar,
    RemlResDiag,
    Gxqe,
    Gxe,
    BlupSnp,
    RemlWfam,
    RemlBivar,
    RemlBivarPrevalence,
    RemlBivarNocove,
    RemlBivarLrtRg,
    RemlBivarNoConstrain,
    Mlma,
    MlmaSubtractGrm,
    MlmaLoco,
    MlmaNoAdjCovar,
    MlmaNoPreadjCovar,
    CojoFile,
    CojoSlct,
    CojoStepwise,
    CojoForward,
    CojoBackward,
    CojoTopSnps,
    CojoActualGeno,
    CojoP,
    RestrictOutputPC,
    CojoCollinear,
    CojoWind,
    CojoJoint,
    CojoCond,
    CojoGc,
    CojoSblup,
    FastBatLdCutoff,
    FastBatWriteSnpset,
    FastBat,
    FastBatGeneList,
    FastBatSetList,
    FastBatWind,
    FastBatSeg,
    MBatSvdGamma,
    MBatWriteSnpset,
    MBatPrintAllP,
    MBatCombo,
    MBatGeneList,
    MBatSetList,
    MBatWind
};

struct LegacyGeneralOptions {
    bool thread_flag_ = false;
    int thread_num_;
    std::string raw_filename_file_;
    std::string raw_summary_file_;
    double gc_cutoff_ = 0.7;

    LegacyGeneralOptions();
};

struct LegacyDataOptions {
    std::string bfile_;
    std::string bfile2_;
    std::string bfile_list_;
    std::string update_sex_file_;
    std::string update_freq_file_;
    std::string update_ref_a_file_;
    std::string keep_indi_file_;
    std::string remove_indi_file_;
    std::string extract_snp_file_;
    std::string exclude_snp_file_;
    std::string extract_snp_name_;
    std::string exclude_snp_name_;
    std::string out_ = "gcta";

    bool snp_major_ = false;
    bool make_bed_flag_ = false;
    bool dose_mach_flag_ = false;
    bool dose_mach_gz_flag_ = false;
    bool dose_beagle_flag_ = false;
    bool bfile2_flag_ = false;
    bool out_freq_flag_ = false;
    bool out_ssq_flag_ = false;
    bool ref_a_ = false;
    bool recode_ = false;
    bool recode_nomiss_ = false;
    bool recode_std_ = false;
    bool save_ram_ = false;
    bool autosome_flag_ = false;

    int bfile_flag_ = 0;
    int autosome_num_ = 22;
    int extract_chr_start_ = 0;
    int extract_chr_end_ = 0;
    int extract_region_chr_ = 0;
    int extract_region_bp_ = 0;
    int extract_region_wind_ = 0;
    int exclude_region_chr_ = 0;
    int exclude_region_bp_ = 0;
    int exclude_region_wind_ = 0;

    std::string dose_file_;
    std::string dose_info_file_;
    std::string update_imp_rsq_file_;

    double maf_ = 0.0;
    double max_maf_ = 0.0;
    double dose_rsq_cutoff_ = 0.0;

    std::vector<std::string> multi_bfiles_;
};

struct LegacyGrmOptions {
    bool ibc_ = false;
    bool ibc_all_ = false;
    bool grm_flag_ = false;
    bool grm_bin_flag_ = true;
    bool m_grm_flag_ = false;
    bool m_grm_bin_flag_ = true;
    bool make_grm_flag_ = false;
    bool make_grm_inbred_flag_ = false;
    bool dominance_flag_ = false;
    bool make_grm_xchar_flag_ = false;
    bool grm_out_bin_flag_ = true;
    bool make_grm_f3_flag_ = false;
    bool align_grm_flag_ = false;
    bool pca_flag_ = false;

    double grm_adj_fac_ = -2.0;
    double grm_cutoff_ = -2.0;
    double rm_high_ld_cutoff_ = -1.0;
    double b_k_threshold_ = -10.0;

    int dosage_compen_ = -2;
    int out_pc_num_ = 20;
    int make_grm_mtd_ = 0;

    std::string grm_file_;
};

struct LegacyPopulationOptions {
    std::string paa_file_;
    std::string pc_file_;
    std::string project_file_;
    std::string pcadjust_list_file_;
    std::string subpopu_file_;

    bool pcl_flag_ = false;
    bool project_flag_ = false;
    bool gwas_data_flag_ = false;
    bool gwas_adj_pc_flag_ = false;
    bool fst_flag_ = false;

    int project_n_ = 0;
    int pc_adj_wind_size_ = 10000;
};

struct LegacyLdOptions {
    std::string ld_file_;
    std::string ld_score_multi_file_;

    bool ld_ = false;
    bool ld_search_ = false;
    bool ld_i_ = false;
    bool ld_score_flag_ = false;
    bool ld_max_rsq_flag_ = false;
    bool ld_mean_rsq_seg_flag_ = false;
    bool ldscore_adj_flag_ = false;

    int ld_step_ = 10;

    double ld_wind_ = 1e7;
    double ld_sig_ = 0.05;
    double ld_prune_rsq_ = -1.0;
    double ld_rsq_cutoff_ = 0.0;
    double ld_seg_ = 1e5;
};

struct LegacySimulationOptions {
    bool simu_qt_flag_ = false;
    bool simu_cc_ = false;
    bool simu_emb_flag_ = false;
    bool simu_output_causal_ = false;
    bool hapmap_genet_dst_ = false;

    int simu_rep_ = 1;
    int simu_case_num_ = 0;
    int simu_control_num_ = 0;
    int simu_eff_mod_ = 0;

    double simu_h2_ = 0.1;
    double simu_k_ = 0.1;
    double simu_seed_;

    std::string simu_causal_;
    std::string hapmap_genet_dst_file_;

    LegacySimulationOptions();
};

struct LegacyRemlOptions {
    bool prevalence_flag_ = false;
    bool reml_force_converge_flag_ = false;
    bool reml_no_converge_flag_ = false;
    bool reml_fixed_var_flag_ = false;

    int mphen_ = 1;
    int mphen2_ = 2;
    int reml_mtd_ = 0;
    int max_iter_ = 100;

    bool reml_allow_constrain_run_ = false;

    double prevalence_ = -2.0;
    double prevalence2_ = -2.0;

    bool reml_flag_ = false;
    bool pred_rand_eff_ = false;
    bool est_fix_eff_ = false;
    bool est_fix_eff_var_ = false;
    bool blup_snp_flag_ = false;
    bool no_constrain_ = false;
    bool reml_lrt_flag_ = false;
    bool no_lrt_ = false;
    bool bivar_reml_flag_ = false;
    bool ignore_ce_ = false;
    bool within_family_ = false;
    bool reml_bending_ = false;
    bool he_reg_flag_ = false;
    bool reml_diag_one_ = false;
    bool bivar_no_constrain_ = false;

    int reml_diag_v_adj_ = 0;
    double reml_diag_mul_ = 0.01;
    int reml_inv_method_ = 0;

    bool cv_blup_ = false;
    bool he_reg_bivar_flag_ = false;

    std::string weight_file_;
    std::string phen_file_;
    std::string qcovar_file_;
    std::string covar_file_;
    std::string qgxe_file_;
    std::string gxe_file_;
    std::string blup_indi_file_;

    std::vector<double> reml_priors_;
    std::vector<double> reml_priors_var_;
    std::vector<double> fixed_rg_val_;

    std::vector<int> reml_drop_ = {1};
};

struct LegacyMlmaOptions {
    bool mlma_flag_ = false;
    bool mlma_loco_flag_ = false;
    bool mlma_no_adj_covar_ = false;

    std::string subtract_grm_file_;
};

struct LegacyCojoOptions {
    std::string massoc_file_;
    std::string massoc_init_snplist_;
    std::string massoc_cond_snplist_;

    int massoc_wind_ = 10000000;
    int massoc_top_snps_ = -1;
    int massoc_mld_slct_alg_ = 0;

    double massoc_p_ = 5e-8;
    double massoc_collinear_ = 0.9;
    double massoc_sblup_fac_ = -1;
    double massoc_gc_val_ = -1;

    bool massoc_slct_flag_ = false;
    bool massoc_joint_flag_ = false;
    bool massoc_sblup_flag_ = false;
    bool massoc_gc_flag_ = false;
    bool massoc_actual_geno_flag_ = false;

    double massoc_out_p_thresh_ = -1;
};

struct LegacyBatOptions {
    bool sbat_seg_flag_ = false;
    double sbat_ld_cutoff_ = std::sqrt(0.9);
    bool sbat_write_snpset_ = false;

    std::string sbat_s_assoc_file_;
    std::string sbat_g_anno_file_;
    std::string sbat_snpset_file_;

    int sbat_wind_ = 50000;
    int sbat_seg_size_ = 100000;

    double mbat_svd_gamma_ = 0.9;
    bool mbat_write_snpset_ = false;

    std::string mbat_s_assoc_file_;
    std::string mbat_g_anno_file_;
    std::string mbat_snpset_file_;

    int mbat_wind_ = 50000;
    bool mbat_print_all_p_ = false;
};

const std::vector<OptionSpec>& all_option_specs();
const OptionRegistry& legacy_option_registry();
std::vector<std::string> v2_supported_flags();
const OptionRegistry& v2_option_registry();
void apply_legacy_general_option(LegacyGeneralOptions& options,
                                 const ParsedOption& option);
void apply_legacy_data_option(LegacyDataOptions& options,
                              LegacyGeneralOptions& general,
                              const ParsedOption& option);
void apply_legacy_grm_option(LegacyGrmOptions& options,
                             LegacyGeneralOptions& general,
                             const ParsedOption& option);
void apply_legacy_population_option(LegacyPopulationOptions& options,
                                    LegacyGrmOptions& grm,
                                    LegacyGeneralOptions& general,
                                    const ParsedOption& option);
void apply_legacy_ld_option(LegacyLdOptions& options,
                            LegacyGeneralOptions& general,
                            const ParsedOption& option);
void apply_legacy_simulation_option(LegacySimulationOptions& options,
                                    const ParsedOption& option);
void apply_legacy_reml_option(LegacyRemlOptions& options,
                              LegacyGrmOptions& grm,
                              LegacyGeneralOptions& general,
                              const ParsedOption& option);
void apply_legacy_bivar_reml_option(LegacyRemlOptions& options,
                                    LegacyGeneralOptions& general,
                                    const ParsedOption& option);
void apply_legacy_mlma_option(LegacyMlmaOptions& options,
                              LegacyRemlOptions& reml,
                              LegacyGeneralOptions& general,
                              const ParsedOption& option);
void apply_legacy_cojo_option(LegacyCojoOptions& options,
                              const ParsedOption& option);
void apply_legacy_bat_option(LegacyBatOptions& options,
                             LegacyGeneralOptions& general,
                             const ParsedOption& option);

} // namespace cli
