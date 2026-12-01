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
 * Mocked by Zhili.
 *
 * This folder contains most majority functions of GCTA.
 * We are moving toward new version by huge mocks on original version.
 * 
 */

#include "cli/LegacyOptions.h"

#include "analysis/BivariateREMLWorkflow.h"
#include "analysis/COJOWorkflow.h"
#include "analysis/GRMAlignment.h"
#include "analysis/GRMConstructionWorkflow.h"
#include "analysis/GRMConversion.h"
#include "analysis/GRMMerge.h"
#include "analysis/GRMPruning.h"
#include "analysis/GRMWorkflow.h"
#include "analysis/GWASSimulationWorkflow.h"
#include "analysis/GeneticDistance.h"
#include "analysis/HEAnalysis.h"
#include "analysis/LDWorkflow.h"
#include "analysis/MBATWorkflow.h"
#include "analysis/MLMAWorkflow.h"
#include "analysis/PCA.h"
#include "analysis/PCAdjustWorkflow.h"
#include "analysis/PCProjectWorkflow.h"
#include "analysis/PopulationWorkflow.h"
#include "analysis/SBATWorkflow.h"
#include "analysis/SNPBLUPWorkflow.h"
#include "analysis/UnivariateREMLWorkflow.h"

#include "data/GenotypeData.h"
#include "data/io/RawIllumina.h"

#include "infra/CommFunc.h"
#include "infra/Logger.h"

#include <omp.h>

#include <cstdio>
#include <stdlib.h>
#include <utility>

void option(int option_num, char* option_str[])
{
    int i = 0, j = 0;

    // OpenMP
    bool thread_flag = false;
    int thread_num = omp_get_max_threads();

    // raw genotype data
    string RG_fname_file = "", RG_summary_file = "";
    double GC_cutoff = 0.7;

    // data management
    string bfile = "", bfile2 = "", bfile_list = "", update_sex_file = "", update_freq_file = "", update_refA_file = "", kp_indi_file = "", rm_indi_file = "", extract_snp_file = "", exclude_snp_file = "", extract_snp_name = "", exclude_snp_name = "", out = "gcta";
    bool SNP_major = false, make_bed_flag = false, dose_mach_flag = false, dose_mach_gz_flag = false, dose_beagle_flag = false, bfile2_flag = false, out_freq_flag = false, out_ssq_flag = false;
    bool ref_A = false, recode = false, recode_nomiss = false, recode_std = false, save_ram = false, autosome_flag = false;
    int bfile_flag = 0, autosome_num = 22, extract_chr_start = 0, extract_chr_end = 0, extract_region_chr = 0, extract_region_bp = 0, extract_region_wind = 0, exclude_region_chr = 0, exclude_region_bp = 0, exclude_region_wind = 0;
    string dose_file = "", dose_info_file = "", update_impRsq_file = "";
    double maf = 0.0, max_maf = 0.0, dose_Rsq_cutoff = 0.0;
    vector<string> multi_bfiles;

    // GRM
    bool ibc = false, ibc_all = false, grm_flag = false, grm_bin_flag = true, m_grm_flag = false, m_grm_bin_flag = true, make_grm_flag = false, make_grm_inbred_flag = false, dominance_flag = false, make_grm_xchar_flag = false, grm_out_bin_flag = true, make_grm_f3_flag = false;
    bool align_grm_flag = false;
    bool pca_flag = false, pcl_flag = false;
    bool project_flag = false;
    double grm_adj_fac = -2.0, grm_cutoff = -2.0, rm_high_ld_cutoff = -1.0, bK_threshold = -10.0;
    int dosage_compen = -2, out_pc_num = 20, make_grm_mtd = 0;
    string grm_file = "", paa_file = "", pc_file = "";
    //pca projection
    string project_file = "";
    int project_N = 0;


    // LD
    string LD_file = "", ld_score_multi_file = "";
    bool LD = false, LD_search = false, LD_i = false, ld_score_flag = false, ld_max_rsq_flag = false, ld_mean_rsq_seg_flag = false, ldscore_adj_flag = false;
    int LD_step = 10;
    double LD_wind = 1e7, LD_sig = 0.05, LD_prune_rsq = -1.0, LD_rsq_cutoff = 0.0, LD_seg = 1e5;

    // initialize paramters for simulation based on real genotype data
    bool simu_qt_flag = false, simu_cc = false, simu_emb_flag = false, simu_output_causal = false;
    int simu_rep = 1, simu_case_num = 0, simu_control_num = 0, simu_eff_mod = 0;
    double simu_h2 = 0.1, simu_K = 0.1, simu_seed = -CommFunc::rand_seed();
    string simu_causal = "";


    // estimate genetic distance based on hapmap_data
    bool hapmap_genet_dst = false;
    string hapmap_genet_dst_file = "";

    // REML analysis
    bool prevalence_flag = false, reml_force_converge_flag = false, reml_no_converge_flag = false, reml_fixed_var_flag = false;
    int mphen = 1, mphen2 = 2, reml_mtd = 0, MaxIter = 100;
    bool reml_allow_constrain_run = false;
    double prevalence = -2.0, prevalence2 = -2.0;
    bool reml_flag = false, pred_rand_eff = false, est_fix_eff = false, est_fix_eff_var = false, blup_snp_flag = false, no_constrain = false, reml_lrt_flag = false, no_lrt = false, bivar_reml_flag = false, ignore_Ce = false, within_family = false, reml_bending = false, HE_reg_flag = false, reml_diag_one = false, bivar_no_constrain = false;
    int reml_diagV_adj = 0;
    double reml_diag_mul = 0.01;
    int reml_inv_method = 0;

    bool cv_blup = false;
    bool HE_reg_bivar_flag = false;
    string weight_file = "";
    string phen_file = "", qcovar_file = "", covar_file = "", qgxe_file = "", gxe_file = "", blup_indi_file = "";
    vector<double> reml_priors, reml_priors_var, fixed_rg_val;
    vector<int> reml_drop;
    reml_drop.push_back(1);

    // Joint analysis of GWAS MA
    string massoc_file = "", massoc_init_snplist = "", massoc_cond_snplist = "";
    int massoc_wind = 1e7, massoc_top_SNPs = -1, massoc_mld_slct_alg = 0;
    double massoc_p = 5e-8, massoc_collinear = 0.9, massoc_sblup_fac = -1, massoc_gc_val = -1;
    bool massoc_slct_flag = false, massoc_joint_flag = false, massoc_sblup_flag = false, massoc_gc_flag = false, massoc_actual_geno_flag = false;
    double massoc_out_pC_thresh = -1;

    // mixed linear model association 
    bool mlma_flag = false, mlma_loco_flag = false, mlma_no_adj_covar = false;
    string subtract_grm_file = "";

    // Fst
    bool fst_flag = false;
    string subpopu_file = "";

    // fastBAT gene-based association test
    bool sbat_seg_flag = false;
    double sbat_ld_cutoff = sqrt(0.9); //option to remove overly correlated snps in SBAT test
    bool sbat_write_snpset = false; //write snplist - used in conjunction with sbat_ld_cutoff
    string sbat_sAssoc_file = "", sbat_gAnno_file = "", sbat_snpset_file = "";
    int sbat_wind = 50000, sbat_seg_size = 1e5;
   
    // mBAT gene-based association test
    // alstep 1 . add flag
    double mbat_svd_gamma = 0.9; //option to remove overly correlated snps in mBAT test
    bool mbat_write_snpset = false; //write snplist _ used in conjunction with mbat_ld_cutoff
    string mbat_sAssoc_file = "", mbat_gAnno_file = "", mbat_snpset_file = "";
    int mbat_wind = 50000;
    bool mbat_print_all_p = false;
   

    double freq_thresh = 0.2;

    // Adjustment for PC
    bool gwas_data_flag = false, gwas_adj_pc_flag = false;
    int pc_adj_wind_size = 10000;
    string pcadjust_list_file = "";

    int argc = option_num;
    vector<char *> argv(option_num + 2);
    for (i = 0; i < option_num; i++) argv[i] = option_str[i];
    argv[option_num] = const_cast<char*>("gcta");
    argv[option_num + 1] = const_cast<char*>("gcta");
    LOGGER << "Accepted options:" << endl;
    for (i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--thread-num") == 0) {
            thread_num = atoi(argv[++i]);
            LOGGER << "--thread-num " << thread_num << endl;
            if (thread_num < 1 || thread_num > 1000) LOGGER.e(0, "\n  --thread-num should be from 1 to 1000.\n");
        }
        else if (strcmp(argv[i], "--threads") == 0) {
            thread_num = atoi(argv[++i]);
            LOGGER << "--threads " << thread_num << endl;
            if (thread_num < 1 || thread_num > 1000) LOGGER.e(0, "\n  --threads should be from 1 to 1000.\n");
        }// raw genotype data
        else if (strcmp(argv[i], "--raw-files") == 0) {
            RG_fname_file = argv[++i];
            LOGGER << "--raw-files " << argv[i] << endl;
        } else if (strcmp(argv[i], "--raw-summary") == 0) {
            RG_summary_file = argv[++i];
            LOGGER << "--raw-summary " << argv[i] << endl;
        } else if (strcmp(argv[i], "--gencall") == 0) {
            GC_cutoff = atof(argv[++i]);
            LOGGER << "--gencall " << GC_cutoff << endl;
            if (GC_cutoff < 0.0 || GC_cutoff > 1.0) LOGGER.e(0, "\n  --gencall should be within the range from 0 to 1.\n");
        }            // data management
        else if (strcmp(argv[i], "--bfile") == 0) {
            bfile_flag = 1;
            bfile = argv[++i];
            LOGGER << "--bfile " << argv[i] << endl;
        } else if (strcmp(argv[i], "--mbfile") == 0) {
            bfile_flag = 2;
            bfile_list = argv[++i];
            LOGGER << "--mbfile " << argv[i] << endl;
        } else if (strcmp(argv[i], "--make-bed") == 0) {
            make_bed_flag = true;
            LOGGER << "--make-bed " << endl;
        } else if (strcmp(argv[i], "--bfile2") == 0) {
            bfile2_flag = true;
            bfile2 = argv[++i];
            LOGGER << "--bfile2 " << argv[i] << endl;
        } else if (strcmp(argv[i], "--dosage-mach") == 0) {
            dose_mach_flag = true;
            dose_beagle_flag = false;
            dose_file = argv[++i];
            dose_info_file = argv[++i];
            LOGGER << "--dosage-mach " << dose_file << " " << dose_info_file << endl;
        } else if (strcmp(argv[i], "--dosage-mach-gz") == 0) {
            dose_mach_gz_flag = true;
            dose_beagle_flag = false;
            dose_file = argv[++i];
            dose_info_file = argv[++i];
            LOGGER << "--dosage-mach-gz " << dose_file << " " << dose_info_file << endl;
        } else if (strcmp(argv[i], "--dosage-beagle") == 0) {
            dose_beagle_flag = true;
            dose_mach_flag = false;
            dose_mach_gz_flag = false;
            dose_file = argv[++i];
            dose_info_file = argv[++i];
            LOGGER << "--dosage-beagle " << dose_file << " " << dose_info_file << endl;
        } else if (strcmp(argv[i], "--imput-rsq") == 0) {
            dose_Rsq_cutoff = atof(argv[++i]);
            LOGGER << "--imput-rsq " << dose_Rsq_cutoff << endl;
            if (dose_Rsq_cutoff < 0.0 || dose_Rsq_cutoff > 1.0) LOGGER.e(0, "\n  --imput-rsq should be within the range from 0 to 1.\n");
        } else if (strcmp(argv[i], "--update-imput-rsq") == 0) {
            update_impRsq_file = argv[++i];
            LOGGER << "--update-imput-rsq " << update_impRsq_file << endl;
            CommFunc::FileExist(update_impRsq_file);
        } else if (strcmp(argv[i], "--update-freq") == 0) {
            update_freq_file = argv[++i];
            LOGGER << "--update-freq " << update_freq_file << endl;
            CommFunc::FileExist(update_freq_file);
        } else if (strcmp(argv[i], "--update-ref-allele") == 0) {
            update_refA_file = argv[++i];
            LOGGER << "--update-ref-allele " << update_refA_file << endl;
            CommFunc::FileExist(update_refA_file);
        } else if (strcmp(argv[i], "--keep") == 0) {
            kp_indi_file = argv[++i];
            LOGGER << "--keep " << kp_indi_file << endl;
            CommFunc::FileExist(kp_indi_file);
        } else if (strcmp(argv[i], "--remove") == 0) {
            rm_indi_file = argv[++i];
            LOGGER << "--remove " << rm_indi_file << endl;
            CommFunc::FileExist(rm_indi_file);
        } else if (strcmp(argv[i], "--update-sex") == 0) {
            update_sex_file = argv[++i];
            LOGGER << "--update-sex " << update_sex_file << endl;
            CommFunc::FileExist(update_sex_file);
        } else if (strcmp(argv[i], "--chr") == 0) {
            extract_chr_start = extract_chr_end = atoi(argv[++i]);
            LOGGER << "--chr " << extract_chr_start << endl;
            if (extract_chr_start < 1 || extract_chr_start > 100) LOGGER.e(0, "\n --chr should be within the range from 1 to 100.\n");
        } else if (strcmp(argv[i], "--autosome-num") == 0) {
            autosome_num = atoi(argv[++i]);
            LOGGER << "--autosome-num " << autosome_num << endl;
            if (autosome_num < 1 || autosome_num > 100) LOGGER.e(0, "\n  invalid number specified after the option --autosome-num.\n");
        } else if (strcmp(argv[i], "--autosome") == 0) {
            autosome_flag = true;
            LOGGER << "--autosome" << endl;
        } else if (strcmp(argv[i], "--extract") == 0) {
            extract_snp_file = argv[++i];
            LOGGER << "--extract " << extract_snp_file << endl;
            CommFunc::FileExist(extract_snp_file);
        } else if (strcmp(argv[i], "--exclude") == 0) {
            exclude_snp_file = argv[++i];
            LOGGER << "--exclude " << exclude_snp_file << endl;
            CommFunc::FileExist(exclude_snp_file);
        } else if (strcmp(argv[i], "--extract-snp") == 0) {
            extract_snp_name = argv[++i];
            LOGGER << "--extract-snp " << extract_snp_name << endl;
        } else if (strcmp(argv[i], "--extract-region-snp") == 0) {
            extract_snp_name = argv[++i];
            extract_region_wind = atoi(argv[++i]);
            LOGGER << "--extract-region-snp " << extract_snp_name << " " << extract_region_wind << "Kb" << endl;
            extract_region_wind *= 1000;
            if(extract_region_wind < 1000 || extract_region_wind > 1e8) LOGGER.e(0, "\n the second parameter of --extract-region is distance in Kb unit. It should take value between 1 and 1e5.");
        } else if (strcmp(argv[i], "--extract-region-bp") == 0) {
            extract_region_chr = atoi(argv[++i]);
            extract_region_bp = atoi(argv[++i]);
            extract_region_wind = atoi(argv[++i]);
            LOGGER << "--extract-region-bp " << extract_region_chr << " " << extract_region_bp << " " << extract_region_wind << "Kb" << endl;
            extract_region_wind *= 1000;
            if(extract_region_wind < 1000 || extract_region_wind > 1e8) LOGGER.e(0, "\n the second parameter of --extract-region is distance in Kb unit. It should take value between 1 and 1e5.");
        } else if (strcmp(argv[i], "--exclude-snp") == 0) {
            exclude_snp_name = argv[++i];
            LOGGER << "--exclude-snp " << exclude_snp_name << endl;
        } else if (strcmp(argv[i], "--exclude-region-snp") == 0) {
            exclude_snp_name = argv[++i];
            exclude_region_wind = atoi(argv[++i]);
            LOGGER << "--exclude-region-snp " << exclude_snp_name << exclude_region_wind << "Kb" << endl;
            exclude_region_wind *= 1000;
            if(exclude_region_wind < 1000 || exclude_region_wind > 1e8) LOGGER.e(0, "\n the second parameter of --exclude-region is distance in Kb unit. It should take value between 1 and 1e5.");
        } else if (strcmp(argv[i], "--exclude-region-bp") == 0) {
            exclude_region_chr = atoi(argv[++i]);
            exclude_region_bp = atoi(argv[++i]);
            exclude_region_wind = atoi(argv[++i]);
            LOGGER << "--exclude-region-bp " << exclude_region_chr << " " << exclude_region_bp << " " << exclude_region_wind << "Kb" << endl;
            exclude_region_wind *= 1000;
            if(exclude_region_wind < 1000 || exclude_region_wind > 1e8) LOGGER.e(0, "\n the second parameter of --exclude-region is distance in Kb unit. It should take value between 1 and 1e5.");
        } else if (strcmp(argv[i], "--maf") == 0) {
            maf = atof(argv[++i]);
            LOGGER << "--maf " << maf << endl;
            if (maf < 0 || maf > 0.5) LOGGER.e(0, "\n  --maf should be within the range from 0 to 0.5.\n");
        } else if (strcmp(argv[i], "--max-maf") == 0) {
            max_maf = atof(argv[++i]);
            LOGGER << "--max-maf " << max_maf << endl;
            if (max_maf <= 0) LOGGER.e(0, "\n  --max-maf should be > 0.\n");
        } else if (strcmp(argv[i], "--out") == 0) {
            out = argv[++i];
            LOGGER << "--out " << out << endl;
        } else if (strcmp(argv[i], "--freq-v1") == 0) {
            out_freq_flag = true;
            thread_flag = true;
            LOGGER << "--freq-v1" << endl;
        } else if (strcmp(argv[i], "--freq") == 0) {
            out_freq_flag = true;
            thread_flag = true;
            LOGGER << "--freq" << endl;
        } else if (strcmp(argv[i], "--ssq") == 0) {
            out_ssq_flag = true;
            LOGGER << "--ssq" << endl;
        } else if (strcmp(argv[i], "--recode") == 0) {
            recode = true;
            thread_flag = true;
            LOGGER << "--recode" << endl;
        } else if (strcmp(argv[i], "--recode-nomiss") == 0) {
            recode_nomiss = true;
            thread_flag = true;
            LOGGER << "--recode-nomiss" << endl;
        } else if (strcmp(argv[i], "--recode-std") == 0) {
            recode_std = true;
            thread_flag = true;
            LOGGER << "--recode-std" << endl;
        } else if (strcmp(argv[i], "--save-ram") == 0) {
            save_ram = true;
            LOGGER << "--save-ram" << endl;
        }// GRM
        else if (strcmp(argv[i], "--paa") == 0) {
            paa_file = argv[++i];
            LOGGER << "--paa " << paa_file << endl;
            CommFunc::FileExist(paa_file);
        } else if (strcmp(argv[i], "--ibc") == 0) {
            ibc = true;
            LOGGER << "--ibc" << endl;
        } else if (strcmp(argv[i], "--ibc-all") == 0) {
            ibc = ibc_all = true;
            LOGGER << "--ibc-all" << endl;
        } else if (strcmp(argv[i], "--mgrm") == 0 || strcmp(argv[i], "--mgrm-bin") == 0) {
            m_grm_flag = true;
            grm_file = argv[++i];
            LOGGER << argv[i - 1] << " " << grm_file << endl;
        } else if (strcmp(argv[i], "--mgrm-gz") == 0) {
            m_grm_flag = true;
            m_grm_bin_flag = false;
            grm_bin_flag = false;
            grm_file = argv[++i];
            LOGGER << "--mgrm-gz " << grm_file << endl;
        } else if (strcmp(argv[i], "--grm") == 0 || strcmp(argv[i], "--grm-bin") == 0) {
            grm_flag = true;
            grm_file = argv[++i];
            LOGGER << argv[i - 1] << " " << grm_file << endl;
        } else if (strcmp(argv[i], "--grm-gz") == 0) {
            grm_flag = true;
            m_grm_bin_flag = false;
            grm_bin_flag = false;
            grm_file = argv[++i];
            LOGGER << "--grm-gz " << grm_file << endl;
        } else if (strcmp(argv[i], "--rm-high-ld") == 0) {
            rm_high_ld_cutoff = atof(argv[++i]);
            LOGGER << "--rm-high-ld " << rm_high_ld_cutoff << endl;
            if (rm_high_ld_cutoff <= 0 || rm_high_ld_cutoff >= 1) LOGGER.e(0, "\n the value to be specified after --rm-high-ld should be within the range from 0 to 1.\n");
        } else if (strcmp(argv[i], "--make-grm") == 0 || strcmp(argv[i], "--make-grm-v1") == 0 || strcmp(argv[i], "--make-grm-bin") == 0) {
            make_grm_flag = true;
            thread_flag = true;
            LOGGER << argv[i] << endl;
        } else if (strcmp(argv[i], "--make-grm-gz") == 0) {
            make_grm_flag = true;
            grm_out_bin_flag = false;
            thread_flag = true;
            LOGGER << "--make-grm-gz" << endl;
        } else if (strcmp(argv[i], "--make-grm-alg") == 0) {
            make_grm_flag = true;
            make_grm_mtd = atoi(argv[++i]);
            thread_flag = true;
            LOGGER << "--make-grm-alg " << make_grm_mtd << endl;
            if (make_grm_mtd < 0 || make_grm_mtd > 1) LOGGER.e(0, "\n --make-grm-alg should be 0 or 1.\n");
        } else if (strcmp(argv[i], "--make-grm-f3") == 0) {
            make_grm_flag = true;
            make_grm_f3_flag = true;
            grm_out_bin_flag = true;
            thread_flag = true;
            LOGGER << "--make-grm-f3" << endl;
        } else if (strcmp(argv[i], "--make-grm-d-v1") == 0 || strcmp(argv[i], "--make-grm-d-bin") == 0) {
            make_grm_flag = true;
            dominance_flag = true;
            thread_flag = true;
            LOGGER << argv[i] << endl;
        } else if (strcmp(argv[i], "--make-grm-d-gz") == 0) {
            make_grm_flag = true;
            dominance_flag = true;
            grm_out_bin_flag = false;
            thread_flag = true;
            LOGGER << "--make-grm-d-gz" << endl;
        } else if (strcmp(argv[i], "--dominance") == 0) {
            dominance_flag = true;
            thread_flag = true;
            LOGGER <<"--dominance"<< endl;
        } else if (strcmp(argv[i], "--make-grm-xchr") == 0 || strcmp(argv[i], "--make-grm-xchr-bin") == 0) {
            make_grm_flag = true;
            make_grm_xchar_flag = true;
            thread_flag = true;
            LOGGER << argv[i] << endl;
        } else if (strcmp(argv[i], "--make-grm-xchr-gz") == 0) {
            make_grm_flag = true;
            make_grm_xchar_flag = true;
            grm_out_bin_flag = false;
            thread_flag = true;
            LOGGER << "--make-grm-xchr-gz" << endl;
        } else if (strcmp(argv[i], "--make-grm-inbred") == 0 || strcmp(argv[i], "--make-grm-inbred-bin") == 0) {
            make_grm_flag = true;
            make_grm_inbred_flag = true;
            thread_flag = true;
            LOGGER << argv[i] << endl;
        } else if (strcmp(argv[i], "--make-grm-inbred-gz") == 0) {
            make_grm_flag = true;
            grm_out_bin_flag = false;
            make_grm_inbred_flag = true;
            thread_flag = true;
            LOGGER << "--make-grm-inbred-gz" << endl;
        } else if (strcmp(argv[i], "--grm-adj") == 0) {
            grm_adj_fac = atof(argv[++i]);
            LOGGER << "--grm-adj " << grm_adj_fac << endl;
            if (grm_adj_fac < 0 || grm_adj_fac > 1) LOGGER.e(0, "\n the value to be specified after --grm-adj should be within the range from 0 to 1.\n");
        } else if (strcmp(argv[i], "--dc") == 0) {
            dosage_compen = atoi(argv[++i]);
            LOGGER << "--dc " << dosage_compen << endl;
            if (dosage_compen != 0 && dosage_compen != 1) LOGGER.e(0, "\n the value to be specified after --dc should be 0 or 1.\n");
        } else if (strcmp(argv[i], "--grm-cutoff") == 0 || strcmp(argv[i], "--grm-cutoff-v1") == 0) {
            grm_cutoff = atof(argv[++i]);
            if (grm_cutoff >= -1 && grm_cutoff <= 2) LOGGER << "--grm-cutoff" << grm_cutoff << endl;
            else grm_cutoff = -2;
        } else if (strcmp(argv[i], "--grm-align") == 0) {
            align_grm_flag = true;
            thread_flag = true;
        } else if (strcmp(argv[i], "--make-bK") == 0) {
            bK_threshold = atof(argv[++i]);
            if (bK_threshold < 0 || bK_threshold > 1) LOGGER.e(0, "\n --make-bK threshold should be range from 0 to 1.\n");
            else LOGGER << "--make-bK " << bK_threshold << endl;
        } else if (strcmp(argv[i], "--pca") == 0) {
            pca_flag = true;
            thread_flag = true;
            i++;
            if (strcmp(argv[i], "gcta") == 0 || strncmp(argv[i], "--", 2) == 0) {
                out_pc_num = 20;
                i--;
            } else out_pc_num = atoi(argv[i]);
            LOGGER << "--pca " << out_pc_num << endl;
            if (out_pc_num < 1) LOGGER.e(0, "\n the value to be specified after --pca should be positive.\n");
        } else if (strcmp(argv[i], "--pc-loading") == 0) {
            pcl_flag = true;
            thread_flag = true;
            pc_file = argv[++i];
            //pcl_grm_N = atoi(argv[++i]);
            LOGGER << "--pc-loading " << pc_file <<  endl;
            //if(pcl_grm_N < 1 || pcl_grm_N > 1e20) LOGGER.e(0, "\n invalid number of SNPs used to calculate PCs."); 
        }else if (strcmp(argv[i], "--project-loading") == 0 ){
            project_flag = true;
            thread_flag = true;
            project_file = argv[++i];
            project_N = atoi(argv[++i]);
            LOGGER << "--project-loading " << project_file << " " << project_N << endl;
            if(project_N < 1 || project_N > 1e3) LOGGER.e(0, "\n invalid number of PCs to output");
        }
        // estimation of LD structure
        else if (strcmp(argv[i], "--ld") == 0) {
            LD = true;
            LD_file = argv[++i];
            LOGGER << "--ld " << LD_file << endl;
            CommFunc::FileExist(LD_file);
        } else if (strcmp(argv[i], "--ld-step") == 0) {
            LD_search = true;
            LD_step = atoi(argv[++i]);
            LOGGER << "--ld-step " << LD_step << endl;
            if (LD_step < 1 || LD_step > 20) LOGGER.e(0, "\n --ld-step should be within the range from 1 to 20.\n");
        } else if (strcmp(argv[i], "--ld-wind") == 0 || strcmp(argv[i], "--ld-pruning-wind") == 0 || strcmp(argv[i], "--make-grm-wt-wind") == 0) {
            LD_wind = atof(argv[++i]);
            LOGGER << argv[i - 1] << " " << LD_wind << endl;
            LD_wind *= 1000;
            if (LD_wind < 1e3 || LD_wind > 2e7) {
                stringstream err_msg;
                err_msg << "\n  " << argv[i - 1] << " should be 1Kb or 20Mb.\n";
                LOGGER.e(0, err_msg.str());
            }
        } else if (strcmp(argv[i], "--ld-sig") == 0) {
            LD_sig = atof(argv[++i]);
            LOGGER << "--ld-sig " << LD_sig << endl;
            if (LD_sig <= 0) LOGGER.e(0, "\n --ld-sig should be > 0.\n");
        } else if (strcmp(argv[i], "--ld-i") == 0) {
            LD_i = true;
            LOGGER << "--ld-i" << endl;
        } else if (strcmp(argv[i], "--ld-pruning") == 0) {
            thread_flag = true;
            LD_prune_rsq = atof(argv[++i]);
            LOGGER << "--ld-pruning " << LD_prune_rsq << endl;
            if (LD_prune_rsq < 0.0001 || LD_prune_rsq > 0.9999) LOGGER.e(0, "\n --ld-pruning should be within the range from 0.0001 to 0.9999.\n");
        } else if (strcmp(argv[i], "--ld-score") == 0) {
            ld_score_flag = true;
            thread_flag = true;
            LOGGER << "--ld-score" << endl;
        } else if (strcmp(argv[i], "--ld-score-adj") == 0) {
            ldscore_adj_flag = true;
            LOGGER << "--ld-score-adj" << endl;
        } else if (strcmp(argv[i], "--ld-score-multi") == 0) {
            ld_score_flag = true;
            thread_flag = true;
            ld_score_multi_file = argv[++i];
            LOGGER << "--ld-score-multi " << ld_score_multi_file << endl;
            CommFunc::FileExist(ld_score_multi_file);
        } else if (strcmp(argv[i], "--ld-rsq-cutoff") == 0) {
            LD_rsq_cutoff = atof(argv[++i]);
            LOGGER << "--ld-rsq-cutoff " << LD_rsq_cutoff << endl;
            if (LD_rsq_cutoff < 0.0 || LD_rsq_cutoff > 1.0) {
                stringstream err_msg;
                err_msg << "\n  " << argv[i - 1] << " should be within the range from 0 to 1.\n";
                LOGGER.e(0, err_msg.str());
            }
        } else if (strcmp(argv[i], "--ld-max-rsq") == 0) {
            ld_max_rsq_flag = true;
            thread_flag = true;
            LOGGER << "--ld-max-rsq" << endl;
        } else if (strcmp(argv[i], "--ld-score-region") == 0) {
            ld_mean_rsq_seg_flag = true;
            thread_flag = true;
            i++;
            if (strcmp(argv[i], "gcta") == 0 || strncmp(argv[i], "--", 2) == 0) {
                LD_seg = 200;
                i--;
            } else LD_seg = atoi(argv[i]);
            LOGGER << "--ld-score-region" << endl;
            if (LD_seg < 10) LOGGER.e(0, "\n the input value for --ld-score-region needs to be > 10.\n");
            LD_seg *= 1000;
        } else if (strcmp(argv[i], "--ld-file") == 0) {
            LD_file = argv[++i];
            LOGGER << "--ld-file " << LD_file << endl;
        }
        // simulation based on real genotype data
        else if (strcmp(argv[i], "--simu-qt") == 0) {
            simu_qt_flag = true;
            LOGGER << "--simu-qt" << endl;
        } else if (strcmp(argv[i], "--simu-cc") == 0) {
            simu_cc = true;
            simu_case_num = atoi(argv[++i]);
            simu_control_num = atoi(argv[++i]);
            LOGGER << "--simu-cc " << simu_case_num << " " << simu_control_num << endl;
            if (simu_case_num < 10) LOGGER.e(0, "--simu-cc, Invalid number of cases. Minimum number 10.");
            if (simu_control_num < 10) LOGGER.e(0, "--simu-cc, Invalid number of controls. Minimum number 10.");
        } else if (strcmp(argv[i], "--simu-rep") == 0) {
            simu_rep = atoi(argv[++i]);
            LOGGER << "--simu-rep " << simu_rep << endl;
            if (simu_rep < 1 || simu_rep > 10000) LOGGER.e(0, "--simu-rep should be within the range from 1 to 10000.");
        } else if (strcmp(argv[i], "--simu-hsq") == 0) {
            simu_h2 = atof(argv[++i]);
            LOGGER << "--simu-hsq " << simu_h2 << endl;
            if (simu_h2 > 1.0 || simu_h2 < 0.0) LOGGER.e(0, "--simu-h2 should be within the range from 0 to 1.");
        } else if (strcmp(argv[i], "--simu-k") == 0) {
            simu_K = atof(argv[++i]);
            LOGGER << "--simu-k " << simu_K << endl;
            if (simu_K > 0.5 || simu_K < 0.0001) LOGGER.e(0, "--simu-K should be within the range from 0.0001 to 0.5.");
        } else if (strcmp(argv[i], "--simu-causal-loci") == 0) {
            simu_causal = argv[++i];
            LOGGER << "--simu-causal-loci " << simu_causal << endl;
            CommFunc::FileExist(simu_causal);
        } else if (strcmp(argv[i], "--simu-embayesb") == 0) { // internal
            simu_emb_flag = true;
            LOGGER << "--simu-embayesb" << endl;
        } else if (strcmp(argv[i], "--simu-ouput-causal") == 0) { // internal
            simu_output_causal = true;
            LOGGER << "--simu-output-causal" << endl;
        } else if (strcmp(argv[i], "--simu-seed") == 0) {
            simu_seed = atof(argv[++i]);
            LOGGER << "--simu-seed " << simu_seed << endl;
            if (simu_seed <= 100) LOGGER.e(0, "--simu-seed should be >100.");
        } else if (strcmp(argv[i], "--simu-eff-mod") == 0) {
            simu_eff_mod = atoi(argv[++i]);
            LOGGER << "--simu-eff-mod " << simu_eff_mod << endl;
            if (simu_eff_mod != 0 && simu_eff_mod !=1) LOGGER.e(0, "--simu-eff-mod should be 0 or 1.");
        }
        else if (strcmp(argv[i], "--hapmap-genet-dst") == 0) { // calculate genetic dst based on HapMap data
            hapmap_genet_dst = true;
            hapmap_genet_dst_file = argv[++i];
            LOGGER << "--hapmap-genet-dst " << hapmap_genet_dst_file << endl;
        }// estimate variance explained by all SNPs
        else if (strcmp(argv[i], "--HEreg") == 0) {
            HE_reg_flag = true;
            thread_flag = true;
            LOGGER << "--HEreg" << endl;
        } else if (strcmp(argv[i], "--HEreg-bivar") == 0) {
            HE_reg_bivar_flag = true;
            thread_flag = true;
            vector<int> mphen_buf;
            while (1) {
                i++;
                if (strcmp(argv[i], "gcta") == 0 || strncmp(argv[i], "--", 2) == 0) break;
                mphen_buf.push_back(atoi(argv[i]));
            }
            i--;
            if (mphen_buf.size() < 2 && mphen_buf.size() > 0) LOGGER.e(0, "\n --HEreg-bivar. Please specify two traits for the bivariate HE regression analysis.");
            if (mphen_buf.size() == 0) {
                mphen = 1;
                mphen2 = 2;
            } else {
                mphen = mphen_buf[0];
                mphen2 = mphen_buf[1];
            }
            if (mphen < 1 || mphen2 < 1 || mphen == mphen2) LOGGER.e(0, "\n --HEreg-bivar. Invalid input parameters.");
            LOGGER << "--HEreg-bivar " << mphen << " " << mphen2 << endl;
        } else if (strcmp(argv[i], "--reml") == 0) {
            reml_flag = true;
            thread_flag = true;
            LOGGER << "--reml" << endl;
            if (m_grm_flag) no_lrt = true;
        } else if (strcmp(argv[i], "--prevalence") == 0) {
            prevalence_flag = true;
            prevalence = atof(argv[++i]);
            LOGGER << "--prevalence " << prevalence << endl;
            if (prevalence <= 0 || prevalence >= 1) LOGGER.e(0, "\n --prevalence should be between 0 to 1.\n");
        } else if (strcmp(argv[i], "--reml-pred-rand") == 0) {
            pred_rand_eff = true;
            LOGGER << "--reml-pred-rand" << endl;
        } else if(strcmp(argv[i], "--cvblup") == 0){
            cv_blup = true;
            LOGGER << "--cvblup" << endl;
        } else if (strcmp(argv[i], "--reml-est-fix") == 0) {
            est_fix_eff = true;
            LOGGER << "--reml-est-fix" << endl;
        } else if (strcmp(argv[i], "--reml-est-fix-varcov") == 0) {
            est_fix_eff = true;
            est_fix_eff_var = true;
            LOGGER << "--reml-est-fix-varcov" << endl;
        } else if (strcmp(argv[i], "--reml-alg") == 0) {
            reml_mtd = atoi(argv[++i]);
            LOGGER << "--reml-alg " << reml_mtd << endl;
            if (reml_mtd < 0 || reml_mtd > 2) LOGGER.e(0, "\n  --reml-alg should be 0, 1 or 2.\n");
        } else if (strcmp(argv[i], "--reml-no-constrain") == 0) {
            reml_flag = true;
            no_constrain = true;
            LOGGER << "--reml-no-constrain" << endl;
        } else if (strcmp(argv[i], "--reml-priors") == 0) {
            while (1) {
                i++;
                if (strcmp(argv[i], "gcta") == 0 || strncmp(argv[i], "--", 2) == 0) break;
                reml_priors.push_back(atof(argv[i]));
            }
            i--;
            LOGGER << "--reml-priors ";
            bool err_flag = false;
            for (j = 0; j < reml_priors.size(); j++) {
                LOGGER << reml_priors[j] << " ";
                if (reml_priors[j] > 1.0 || reml_priors[j] < -10.0) err_flag = true;
            }
            LOGGER << endl;
            if (err_flag || reml_priors.empty()) LOGGER.e(0, "\n  --reml-priors. Prior values of variance explained should be between 0 and 1.\n");
        } else if (strcmp(argv[i], "--reml-priors-var") == 0  || strcmp(argv[i], "--reml-fixed-var") == 0) {
            string s_buf = argv[i];
            if(s_buf == "--reml-fixed-var") reml_fixed_var_flag = true;
            while (1) {
                i++;
                if (strcmp(argv[i], "gcta") == 0 || strncmp(argv[i], "--", 2) == 0) break;
                reml_priors_var.push_back(atof(argv[i]));
            }
            i--;
            LOGGER << s_buf << " ";
            bool err_flag = false;
            for (j = 0; j < reml_priors_var.size(); j++) {
                LOGGER << reml_priors_var[j] << " ";
                if (reml_priors_var[j] < 0.0) err_flag = true;
            }
            LOGGER << endl;
            if (reml_priors_var.empty()) LOGGER.e(0, "\n  " + s_buf + ". Prior values of variance components are required.\n");
        } else if (strcmp(argv[i], "--reml-no-lrt") == 0) {
            no_lrt = true;
            LOGGER << "--reml-no-lrt" << endl;
        } else if (strcmp(argv[i], "--reml-lrt") == 0) {
            no_lrt = false;
            reml_lrt_flag = true;
            reml_drop.clear();
            while (1) {
                i++;
                if (strcmp(argv[i], "gcta") == 0 || strncmp(argv[i], "--", 2) == 0) break;
                reml_drop.push_back(atoi(argv[i]));
            }
            i--;
            LOGGER << "--reml-lrt ";
            bool err_flag = false;
            for (j = 0; j < reml_drop.size(); j++) {
                LOGGER << reml_drop[j] << " ";
                if (reml_drop[j] < 1) err_flag = true;
            }
            LOGGER << endl;
            if (err_flag || reml_drop.empty()) LOGGER.e(0, "\n invalid values specified after --reml-lrt.\n");
        } else if (strcmp(argv[i], "--reml-maxit") == 0) {
            MaxIter = atoi(argv[++i]);
            LOGGER << "--reml-maxit " << MaxIter << endl;
            if (MaxIter < 1 || MaxIter > 10000) LOGGER.e(0, "\n --reml-maxit should be within the range from 1 to 10000.\n");
        } else if (strcmp(argv[i], "--reml-bendV") == 0) {
            LOGGER << "--reml-bendV " << endl;
        } else if (strcmp(argv[i], "--reml-force-converge") == 0) {
            reml_force_converge_flag = true;
            LOGGER << "--reml-force-converge " << endl;
        } else if (strcmp(argv[i], "--reml-allow-no-converge") == 0) {
            reml_no_converge_flag = true;
            LOGGER << "--reml-allow-no-converge " << endl;
        } else if (strcmp(argv[i], "--reml-bending") == 0) {
            reml_bending = true;
            LOGGER << "--reml-bending " << endl;
        }else if (strcmp(argv[i], "--reml-amzvc") == 0){
            reml_allow_constrain_run = true;
            LOGGER << "--reml-amzvc" << endl;
        } else if (strcmp(argv[i], "--reml-diag-one") == 0) {
            reml_diag_one = true;
            LOGGER << "--reml-diag-one " << endl;
        } else if (strcmp(argv[i], "--reml-diagV-adj") == 0) {
            reml_diagV_adj = atoi(argv[++i]);
            LOGGER << "--reml-diagV-adj " << reml_diagV_adj << endl;
        } else if(strcmp(argv[i], "--reml-diag-mul") == 0) {
            reml_diag_mul = stod(argv[++i]);
            LOGGER << "--reml-diag-mul " << reml_diag_mul << endl;
        } else if(strcmp(argv[i], "--reml-inv-mtd") == 0){
            reml_inv_method = stoi(argv[++i]);
            LOGGER << "--reml-inv-mtd " << reml_inv_method << endl;
        } else if (strcmp(argv[i], "--pheno") == 0) {
            phen_file = argv[++i];
            LOGGER << "--pheno " << phen_file << endl;
            CommFunc::FileExist(phen_file);
        } else if (strcmp(argv[i], "--mpheno") == 0) {
            mphen = atoi(argv[++i]);
            LOGGER << "--mpheno " << mphen << endl;
            if (mphen < 1) LOGGER.e(0, "--mpheno should be > 0.");
        } else if (strcmp(argv[i], "--qcovar") == 0) {
            qcovar_file = argv[++i];
            LOGGER << "--qcovar " << qcovar_file << endl;
            CommFunc::FileExist(qcovar_file);
        } else if (strcmp(argv[i], "--covar") == 0) {
            covar_file = argv[++i];
            LOGGER << "--covar " << covar_file << endl;
            CommFunc::FileExist(covar_file);
        } else if (strcmp(argv[i], "--reml-res-diag") == 0){
            weight_file = argv[++i];
            LOGGER << "--reml-res-diag " << weight_file << endl;
            CommFunc::FileExist(weight_file);
        } else if (strcmp(argv[i], "--gxqe") == 0) {
            qgxe_file = argv[++i];
            LOGGER << "--gxqe " << qgxe_file << endl;
            CommFunc::FileExist(qgxe_file);
        } else if (strcmp(argv[i], "--gxe") == 0) {
            gxe_file = argv[++i];
            LOGGER << "--gxe " << gxe_file << endl;
            CommFunc::FileExist(gxe_file);
        } else if (strcmp(argv[i], "--blup-snp") == 0) {
            blup_snp_flag = true;
            blup_indi_file = argv[++i];
            LOGGER << "--blup-snp " << blup_indi_file << endl;
            CommFunc::FileExist(blup_indi_file);
        } else if (strcmp(argv[i], "--reml-wfam") == 0) {
            reml_flag = true;
            within_family = true;
            LOGGER << "--reml-wfam " << endl;
        } else if (strcmp(argv[i], "--reml-bivar") == 0) {
            bivar_reml_flag = true;
            thread_flag = true;
            vector<int> mphen_buf;
            while (1) {
                i++;
                if (strcmp(argv[i], "gcta") == 0 || strncmp(argv[i], "--", 2) == 0) break;
                mphen_buf.push_back(atoi(argv[i]));
            }
            i--;
            if (mphen_buf.size() < 2 && mphen_buf.size() > 0) LOGGER.e(0, "\n --reml-bivar. Please specify two traits for the bivariate REML analysis.");
            if (mphen_buf.size() == 0) {
                mphen = 1;
                mphen2 = 2;
            } else {
                mphen = mphen_buf[0];
                mphen2 = mphen_buf[1];
            }
            if (mphen < 1 || mphen2 < 1 || mphen == mphen2) LOGGER.e(0, "\n --reml-bivar. Invalid input parameters.");
            LOGGER << "--reml-bivar " << mphen << " " << mphen2 << endl;
        } else if (strcmp(argv[i], "--reml-bivar-prevalence") == 0) {
            vector<double> K_buf;
            while (1) {
                i++;
                if (strcmp(argv[i], "gcta") == 0 || strncmp(argv[i], "--", 2) == 0) break;
                K_buf.push_back(atof(argv[i]));
            }
            i--;
            if (K_buf.size() < 1 || K_buf.size() > 2) LOGGER.e(0, "\n  --reml-bivar-prevalence. Please specify the prevalence of the two diseases.");
            if (K_buf.size() == 2) {
                if (K_buf[0] < 0.0 || K_buf[0] > 1.0 || K_buf[1] < 0.0 || K_buf[1] > 1.0) LOGGER.e(0, "\n  --reml-bivar-prevalence. Disease prevalence should be between 0 and 1.");
                LOGGER << "--reml-bivar-prevalence " << K_buf[0] << " " << K_buf[1] << endl;
                prevalence = K_buf[0];
                prevalence2 = K_buf[1];
            } else {
                if (K_buf[0] < 0.0 || K_buf[0] > 1.0) LOGGER.e(0, "\n --reml-bivar-prevalence. Disease prevalence should be between 0 and 1.");
                LOGGER << "--reml-bivar-prevalence " << K_buf[0] << endl;
                prevalence = prevalence2 = K_buf[0];
            }
        } else if (strcmp(argv[i], "--reml-bivar-nocove") == 0) {
            ignore_Ce = true;
            LOGGER << "--reml-bivar-nocove" << endl;
        } else if (strcmp(argv[i], "--reml-bivar-lrt-rg") == 0) {
            while (1) {
                i++;
                if (strcmp(argv[i], "gcta") == 0 || strncmp(argv[i], "--", 2) == 0) break;
                fixed_rg_val.push_back(atof(argv[i]));
            }
            i--;
            LOGGER << "--reml-bivar-lrt-rg ";
            bool err_flag = false;
            for (j = 0; j < fixed_rg_val.size(); j++) {
                LOGGER << fixed_rg_val[j] << " ";
                if (fixed_rg_val[j] > 1.0 || fixed_rg_val[j]<-1.0) err_flag = true;
            }
            LOGGER << endl;
            if (err_flag || fixed_rg_val.empty()) LOGGER.e(0, "\n --reml-bivar-lrt-rg. Any input parameter should be within the range from -1 to 1.\n");
            bool haveZero = false;
            if (CommFunc::FloatEqual(fixed_rg_val[0], 0.0)) haveZero = true;
            for (j = 1; j < fixed_rg_val.size(); j++) {
                if ((CommFunc::FloatNotEqual(fixed_rg_val[0], 0.0) && haveZero) || (CommFunc::FloatEqual(fixed_rg_val[0], 0.0) && !haveZero)) LOGGER.e(0, "\n --reml-bivar-lrt-rg. Input parameters should be all zero or all non-zero values.\n");
            }
        } else if (strcmp(argv[i], "--reml-bivar-no-constrain") == 0) {
            bivar_no_constrain = true;
            LOGGER << "--reml-bivar-no-constrain" << endl;
        } else if (strcmp(argv[i], "--cojo-file") == 0) {
            massoc_file = argv[++i];
            LOGGER << "--cojo-file " << massoc_file << endl;
            CommFunc::FileExist(massoc_file);
        } else if (strcmp(argv[i], "--cojo-slct") == 0) {
            massoc_slct_flag = true;
            massoc_mld_slct_alg = 0;
            LOGGER << "--cojo-slct" << endl;
        } else if (strcmp(argv[i], "--cojo-stepwise") == 0) {
            massoc_slct_flag = true;
            massoc_mld_slct_alg = 0;
            LOGGER << "--cojo-stepwise" << endl;
        } else if (strcmp(argv[i], "--cojo-forward") == 0) {
            massoc_slct_flag = true;
            massoc_mld_slct_alg = 1;
            LOGGER << "--cojo-forward" << endl;
        } else if (strcmp(argv[i], "--cojo-backward") == 0) {
            massoc_slct_flag = true;
            massoc_mld_slct_alg = 2;
            LOGGER << "--cojo-backward" << endl;
        } else if (strcmp(argv[i], "--cojo-top-SNPs") == 0) {
            massoc_slct_flag = true;
            massoc_top_SNPs = atoi(argv[++i]);
            LOGGER << "--cojo-top-SNPs " << massoc_top_SNPs << endl;
            if (massoc_top_SNPs < 1 || massoc_top_SNPs > 10000) LOGGER.e(0, "\n --cojo-top-SNPs should be within the range from 1 to 10000.\n");
        } else if (strcmp(argv[i], "--cojo-actual-geno") == 0) {
            massoc_actual_geno_flag = false;
            LOGGER << "--cojo-actual-geno is deprecated currently." << endl;
        } else if (strcmp(argv[i], "--cojo-p") == 0) {
            massoc_p = atof(argv[++i]);
            LOGGER << "--cojo-p " << massoc_p << endl;
            if (massoc_p > 0.05 || massoc_p <= 0) LOGGER.e(0, "\n --cojo-p should be within the range from 0 to 0.05.\n");
        } else if (strcmp(argv[i], "--restrict-output-pC") == 0) {
            massoc_out_pC_thresh = strtod(argv[++i], NULL);
        } else if (strcmp(argv[i], "--cojo-collinear") == 0) {
            massoc_collinear = atof(argv[++i]);
            LOGGER << "--cojo-collinear " << massoc_collinear << endl;
            if (massoc_collinear > 0.99 || massoc_collinear < 0.01) LOGGER.e(0, "\n --cojo-collinear should be within the ragne from 0.01 to 0.99.\n");
        } else if (strcmp(argv[i], "--cojo-wind") == 0) {
            massoc_wind = atoi(argv[++i]);
            LOGGER << "--cojo-wind " << massoc_wind << endl;

            // debug
            if (massoc_wind > 100000) LOGGER.e(0, "\n invalid value for --cojo-wind. Valid range: 100 ~ 100000\n");

            //if (massoc_wind < 100 || massoc_wind > 100000) LOGGER.e(0, "\n invalid value for --cojo-wind. Valid range: 100 ~ 100000\n");
            massoc_wind *= 1000;
        } else if (strcmp(argv[i], "--cojo-joint") == 0) {
            massoc_joint_flag = true;
            LOGGER << "--cojo-joint" << endl;
        } else if (strcmp(argv[i], "--cojo-cond") == 0) {
            massoc_cond_snplist = argv[++i];
            LOGGER << "--cojo-cond " << massoc_cond_snplist << endl;
        } else if (strcmp(argv[i], "--cojo-gc") == 0) {
            massoc_gc_flag = true;
            i++;
            if (strcmp(argv[i], "gcta") == 0 || strncmp(argv[i], "--", 2) == 0) {
                massoc_gc_val = -1;
                i--;
            } else {
                massoc_gc_val = atof(argv[i]);
                if (massoc_gc_val < 1 || massoc_gc_val > 10) LOGGER.e(0, "\n invalid value specified after --cojo-gc.\n");
            }
            LOGGER << "--cojo-gc " << ((massoc_gc_val < 0) ? "" : argv[i]) << endl;
        } else if (strcmp(argv[i], "--cojo-sblup") == 0) {
            massoc_sblup_flag = true;
            massoc_sblup_fac = atof(argv[++i]);
            LOGGER << "--cojo-sblup " << massoc_sblup_fac << endl;
            if (massoc_sblup_fac < 0) LOGGER.e(0, "\n invalid value for --cojo-sblup.\n");
        } else if (strcmp(argv[i], "--mlma") == 0) {
            reml_flag = false;
            mlma_flag = true;
            thread_flag = true;
            LOGGER << "--mlma " << endl;
        } else if (strcmp(argv[i], "--mlma-subtract-grm") == 0) {
            subtract_grm_file = argv[++i];
            LOGGER << "--mlma-subtract-grm " << subtract_grm_file << endl;
        } else if (strcmp(argv[i], "--mlma-loco") == 0) {
            reml_flag = false;
            mlma_loco_flag = true;
            thread_flag = true;
            LOGGER << "--mlma-loco " << endl;
        } else if (strcmp(argv[i], "--mlma-no-adj-covar") == 0) {
            mlma_no_adj_covar = true;
            LOGGER << "--mlma-no-adj-covar (use --mlma-no-preadj-covar instead)" << endl;
        } else if (strcmp(argv[i], "--mlma-no-preadj-covar") == 0) {
            mlma_no_adj_covar = true;	
            LOGGER << "--mlma-no-preadj-covar" << endl;	
        } else if (strcmp(argv[i], "--fst") == 0) {
            fst_flag = true;
            LOGGER << "--fst " << endl;
        } else if (strcmp(argv[i], "--sub-popu") == 0) {
            subpopu_file = argv[++i];
            LOGGER << "--sub-popu " << subpopu_file << endl;
            CommFunc::FileExist(subpopu_file);
        }
        else if (strcmp(argv[i], "--fastBAT-ld-cutoff") == 0) {
            sbat_ld_cutoff = sqrt(atof(argv[++i]));
            LOGGER << "--fastBAT-ld-cutoff " << sbat_ld_cutoff * sbat_ld_cutoff << endl;
            if (sbat_ld_cutoff <= 0.1) LOGGER.e(0, "\n --fastBAT_ld_cutoff should be > 0.1\n");
        } else if (strcmp(argv[i], "--fastBAT-write-snpset") == 0) {
            sbat_write_snpset = true;
            LOGGER << "--fastBAT-write-snpset" << endl;
        } else if (strcmp(argv[i], "--fastBAT") == 0) {
            sbat_sAssoc_file = argv[++i];
            LOGGER << "--fastBAT " << sbat_sAssoc_file << endl;
            CommFunc::FileExist(sbat_sAssoc_file);
        } else if (strcmp(argv[i], "--fastBAT-gene-list") == 0) {
            sbat_gAnno_file = argv[++i];
            LOGGER << "--fastBAT-gene-list " << sbat_gAnno_file << endl;
            CommFunc::FileExist(sbat_gAnno_file);
        } else if (strcmp(argv[i], "--fastBAT-set-list") == 0) {
            sbat_snpset_file = argv[++i];
            LOGGER << "--fastBAT-set-list " << sbat_snpset_file << endl;
            CommFunc::FileExist(sbat_snpset_file);
        } else if (strcmp(argv[i], "--fastBAT-wind") == 0) {
            sbat_wind = atoi(argv[++i]);
            LOGGER << "--fastBAT-wind " << sbat_wind << endl;
            if (sbat_wind < 0 || sbat_wind > 1000) LOGGER.e(0, "\n invalid value for --fastBAT-wind. Valid range: 0 ~ 1000\n");
            sbat_wind *= 1000;
        } else if (strcmp(argv[i], "--fastBAT-seg") == 0) {
            sbat_seg_flag = true;
            thread_flag = true;
            i++;
            if (strcmp(argv[i], "gcta") == 0 || strncmp(argv[i], "--", 2) == 0) {
                sbat_seg_size = 100;
                i--;
            } else sbat_seg_size = atoi(argv[i]);
            LOGGER << "--fastBAT-seg " << sbat_seg_size << endl;
            if (sbat_seg_size < 10 || sbat_seg_size > 10000) LOGGER.e(0, "\n invalid value for --fastBAT-seg. Valid range: 10 ~ 10000\n");
            sbat_seg_size *= 1000;
        }
        else if (strcmp(argv[i], "--mBAT-svd-gamma") == 0) {
            mbat_svd_gamma = atof(argv[++i]);
            LOGGER << "--mBAT-svd-gamma " << mbat_svd_gamma << endl;
            if (mbat_svd_gamma <= 0.8) LOGGER.e(0, "\n --mBAT-svd-gamma recommend to be 0.9\n");
        } else if (strcmp(argv[i], "--mBAT-write-snpset") == 0) {
            mbat_write_snpset = true;
            LOGGER << "--mBAT-write-snpset" << endl;
        } else if (strcmp(argv[i], "--mBAT-print-all-p") == 0) {
            mbat_print_all_p = true;
            LOGGER << "--mBAT-print-all-p" << endl;
        } else if (strcmp(argv[i], "--mBAT-combo") == 0) {
            mbat_sAssoc_file = argv[++i];
            LOGGER << "--mBAT-combo " << mbat_sAssoc_file << endl;
            CommFunc::FileExist(mbat_sAssoc_file);
        } else if (strcmp(argv[i], "--mBAT-gene-list") == 0) {
            mbat_gAnno_file = argv[++i];
            LOGGER << "--mBAT-gene-list " << mbat_gAnno_file << endl;
            CommFunc::FileExist(mbat_gAnno_file);
        } else if (strcmp(argv[i], "--mBAT-set-list") == 0) {
            mbat_snpset_file = argv[++i];
            LOGGER << "--mBAT-set-list " << mbat_snpset_file << endl;
            CommFunc::FileExist(mbat_snpset_file);
        } else if (strcmp(argv[i], "--mBAT-wind") == 0) {
            mbat_wind = atoi(argv[++i]);
            LOGGER << "--mBAT-wind " << mbat_wind << endl;
            if (mbat_wind < 0 || mbat_wind > 1000) LOGGER.e(0, "\n invalid value for --mBAT-wind. Valid range: 0 ~ 1000\n");
            mbat_wind *= 1000;
        } else if (strcmp(argv[i], "--gwas-adj-pc") == 0) {
            gwas_data_flag = true;
            pcadjust_list_file  = argv[++i];
            LOGGER << "--gwas-adj-pc " << pcadjust_list_file << endl;
            CommFunc::FileExist(pcadjust_list_file);
        } else if (strcmp(argv[i], "--gwas-adj-pc-wind") == 0) {
            pc_adj_wind_size = atoi(argv[++i]);
            LOGGER << "--gwas-adj-pc-wind " << pc_adj_wind_size << endl;
        } 
        else if (strcmp(argv[i], "gcta") == 0) break;
        else {
            stringstream errmsg;
            errmsg << "\n  invalid option \"" << argv[i] << "\".\n";
            LOGGER.e(0, errmsg.str());
        }
    }
    // conflicted options
    LOGGER << endl;
    if (bfile2_flag && !bfile_flag) LOGGER.e(0, "the option --bfile2 should always go with the option --bfile.");
    if(bfile_flag && grm_cutoff>-1.0) LOGGER.e(0, "the --grm-cutoff option is invalid when used in combination with the --bfile option.");
    if (m_grm_flag) {
        if (grm_flag) {
            grm_flag = false;
            LOGGER << "Warning: --grm option suppressed by the --mgrm option." << endl;
        }
        if (grm_cutoff>-1.0) {
            grm_cutoff = -2.0;
            LOGGER << "Warning: --grm-cutoff option suppressed by the --mgrm option." << endl;
        }
    }
    if (pca_flag) {
        if (grm_adj_fac>-1.0) {
            grm_adj_fac = -2.0;
            LOGGER << "Warning: --grm-adj option suppressed by the --pca option." << endl;
        } else if (dosage_compen>-1) {
            grm_adj_fac = -2;
            LOGGER << "Warning: --dosage-compen option suppressed by the --pca option." << endl;
        }
    }
    if (!gxe_file.empty() && !grm_flag && !m_grm_flag) {
        LOGGER << "Warning: --gxe option is ignored because there is no --grm or --mgrm option specified." << endl;
        gxe_file = "";
    }
    if (pred_rand_eff && !grm_flag && !m_grm_flag) {
        LOGGER << "Warning: --reml-pred-rand option is ignored because there is no --grm or --mgrm option specified." << endl;
        pred_rand_eff = false;
    }
    if (cv_blup && !grm_flag && !m_grm_flag) {
        LOGGER << "Warning: --cvblup option is ignored because there is no --grm or --mgrm option specified." << endl;
        cv_blup = false;
    }
    if(cv_blup && pred_rand_eff){
        LOGGER << "Warning: --reml-pred-rand options is ignored because --cvblup does more than this option" << endl;
        pred_rand_eff = false;
    }

    if (dosage_compen>-1 && update_sex_file.empty()) LOGGER.e(0, "you need to specify the sex information for the individuals by the option --update-sex because of the use of the –dc option.");
    if (bfile2_flag && update_freq_file.empty()) LOGGER.e(0, "you need to update the allele frequency by the option --update-freq because there are two datasets.");
    if ((dose_beagle_flag || dose_mach_flag || dose_mach_gz_flag) && dominance_flag) LOGGER.e(0, "unable to calculate the GRM for dominance effect using imputed dosage data.");
    if (make_grm_xchar_flag && dominance_flag) LOGGER.e(0, "unable to calculate the GRM for dominance effect for the X chromosome.");
    if (mlma_flag || mlma_loco_flag) {
        if (!gxe_file.empty()) LOGGER << "Warning: the option --gxe option is disabled in this analysis." << endl;
        if (!update_sex_file.empty()) LOGGER << "Warning: the option --update-sex option is disabled in this analysis." << endl;
        if (grm_adj_fac>-1.0) LOGGER << "Warning: the option --grm-adj option is disabled in this analysis." << endl;
        if (dosage_compen>-1.0) LOGGER << "Warning: the option --dc option is disabled in this analysis." << endl;
        if (est_fix_eff) LOGGER << "Warning: the option --reml-est-fix option is disabled in this analysis." << endl;
        if (est_fix_eff_var) LOGGER << "Warning: the option --reml-est-fix-varcov option is disabled in this analysis." << endl;
        if (pred_rand_eff) LOGGER << "Warning: the option --reml-pred-rand option is disabled in this analysis." << endl;
        if(cv_blup) LOGGER << "Warning: the option --cvblup option is disabled in this analysis." << endl;
        if (reml_lrt_flag) LOGGER << "Warning: the option --reml-lrt option is disabled in this analysis." << endl; 
    }
    if(bivar_reml_flag && prevalence_flag) LOGGER.e(0, "--prevalence option is not compatible with --reml-bivar option. Please check the --reml-bivar-prevalence option!");

    if(pcl_flag && gwas_data_flag) {
        pcl_flag = false; gwas_adj_pc_flag = true; thread_flag = false;
    }
    // OpenMP
    if (thread_flag) {
        if (thread_num == 1) LOGGER << "Note: This is a multi-thread program. You could specify the number of threads by the --thread-num option to speed up the computation if there are multiple processors in your machine." << endl;
        else LOGGER << "Note: the program will be running on " << thread_num << " threads." << endl;
    }

    // set autosome
    if (autosome_flag) {
        if(extract_chr_start == extract_chr_end && extract_chr_start != 0){
            LOGGER << "Warning: --autosome option omitted. You have specified the chromosome to analysis." << endl;
        }else{
            extract_chr_start = 1;
            extract_chr_end = autosome_num;
        }
    }
    if (make_grm_xchar_flag) extract_chr_start = extract_chr_end = (autosome_num + 1);

    // Implement
    LOGGER << endl;
    if (!RG_fname_file.empty()) {
        if (RG_summary_file.empty()) LOGGER.e(0, "please input the summary information for the raw data files by the option --raw-summary.");
        RawIllumina::convert(RG_summary_file, RG_fname_file, GC_cutoff, out);
        return;
    }
    if (bfile_flag && hapmap_genet_dst) {
        vector<GeneticDistance::Marker> markers = GeneticDistance::readPlinkBim(bfile + ".bim");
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
        DenseGRM::MatrixData data = DenseGRM::read(
            grm_file, static_cast<int>(samples.keep.size()),
            grm_bin_flag || m_grm_bin_flag, true, false);
        data.counts.resize(0, 0);
        PCA::write(data.matrix, samples.familyIds, samples.individualIds,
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
        DenseGRM::MatrixData data = DenseGRM::read(
            grm_file, static_cast<int>(ids.ids.size()),
            grm_bin_flag || m_grm_bin_flag, false, false);
        GRMPruning::apply(data.matrix, data.counts, samples.keep, bK_threshold, false);
        const DenseGRM::Output output{data.matrix, data.counts,
            samples.familyIds, samples.individualIds, samples.keep};
        DenseGRM::write(output, out, grm_out_bin_flag);
        return;
    }
    if (grm_terminal && !pca_flag && !make_grm_flag && align_grm_flag) {
        GRMAlignment::align(grm_file, grm_bin_flag || m_grm_bin_flag);
        return;
    }
    GenotypeData *pter_gcta = new GenotypeData(autosome_num, rm_high_ld_cutoff, out);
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
            LOGGER << "There are two datasets specified (in PLINK binary PED format).\nReading dataset 1 ..." << endl;
            if (update_freq_file.empty()) LOGGER.e(0, "since there are two datasets, you should update the allele frequencies calculated from the combined dataset.");
        }
        // Read the list, if there are multiple bfiles
        if(bfile_flag==2) multi_bfiles = pter_gcta->read_bfile_list(bfile_list);
        // Start to read the genotypes
        if(bfile_flag==1) pter_gcta->read_famfile(bfile + ".fam");
        else pter_gcta->read_multi_famfiles(multi_bfiles);
        if (!kp_indi_file.empty()) pter_gcta->keep_indi(kp_indi_file);
        if (!rm_indi_file.empty()) pter_gcta->remove_indi(rm_indi_file);
        if (!update_sex_file.empty()) pter_gcta->update_sex(update_sex_file);
        if (!blup_indi_file.empty()) pter_gcta->read_indi_blup(blup_indi_file);
        if(bfile_flag==1) pter_gcta->read_bimfile(bfile + ".bim");
        else pter_gcta->read_multi_bimfiles(multi_bfiles);
        if (!extract_snp_file.empty()) pter_gcta->extract_snp(extract_snp_file);
        if (extract_chr_start > 0) pter_gcta->extract_chr(extract_chr_start, extract_chr_end);
        if(extract_region_chr>0) pter_gcta->extract_region_bp(extract_region_chr, extract_region_bp, extract_region_wind);
        if (!extract_snp_name.empty()){
            if(extract_region_wind>0) pter_gcta->extract_region_snp(extract_snp_name, extract_region_wind);
            else pter_gcta->extract_single_snp(extract_snp_name);
        }
        if (!exclude_snp_file.empty()) pter_gcta->exclude_snp(exclude_snp_file);
        if(exclude_region_chr>0) pter_gcta->exclude_region_bp(exclude_region_chr, exclude_region_bp, exclude_region_wind);
        if (!exclude_snp_name.empty()) {
            if(exclude_region_wind>0) pter_gcta->exclude_region_snp(exclude_snp_name, exclude_region_wind);
            else pter_gcta->exclude_single_snp(exclude_snp_name);
        }
        if (!update_refA_file.empty()) pter_gcta->update_ref_A(update_refA_file);
        if (LD) pter_gcta->read_LD_target_SNPs(LD_file);
        if(bfile_flag==1) pter_gcta->read_bedfile(bfile + ".bed");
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
        else if (LD_prune_rsq>-1.0) runLd(LDWorkflow::Operation::Prune);
        else if (ld_score_flag){
            if(ld_score_multi_file.empty()) runLd(LDWorkflow::Operation::MeanRsq);
            else runLd(LDWorkflow::Operation::MultiSet);
        }
        else if (ld_mean_rsq_seg_flag) runLd(LDWorkflow::Operation::Region);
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
        }
        else if (!massoc_cond_snplist.empty()) {
            COJOWorkflow::Options options = cojoOptions();
            options.operation = COJOWorkflow::Operation::Conditional;
            options.givenSnplistFile = massoc_cond_snplist;
            options.conditionalOutputThreshold = massoc_out_pC_thresh;
            runCojo(options);
        }
        else if (massoc_sblup_flag) {
            COJOWorkflow::Options options = cojoOptions();
            options.operation = COJOWorkflow::Operation::Sblup;
            options.sblupLambda = massoc_sblup_fac;
            runCojo(options);
        }

        else if (simu_qt_flag || simu_cc) runSimulation();
        else if (make_bed_flag) pter_gcta->save_plink();
        else if (fst_flag) runPopulation(PopulationWorkflow::Operation::Fst);
        else if (!sbat_sAssoc_file.empty()){
            if(!sbat_gAnno_file.empty()) runSbat(SBATWorkflow::Operation::Gene);
            else if(!sbat_snpset_file.empty()) runSbat(SBATWorkflow::Operation::Set);
            else if(sbat_seg_flag) runSbat(SBATWorkflow::Operation::Segment);
        }
        else if(!mbat_sAssoc_file.empty()){
           if(!mbat_gAnno_file.empty()) runMbat(MBATWorkflow::Operation::Gene);
           else if(!mbat_snpset_file.empty()) runMbat(MBATWorkflow::Operation::Set);
        }
        else if(gwas_adj_pc_flag) {
            pcl_flag=false;
            PCAdjustWorkflow::Options options;
            options.listFile = pcadjust_list_file;
            options.pcFile = pc_file;
            options.frequencyThreshold = freq_thresh;
            options.windowSize = pc_adj_wind_size;
            PCAdjustWorkflow workflow(std::move(*pter_gcta), options);
            workflow.run();
        }
        else if(pcl_flag) runPcProject(PCProjectWorkflow::Operation::PcLoading);
        else if(project_flag) runPcProject(PCProjectWorkflow::Operation::Project);
    } else if (dose_beagle_flag || dose_mach_flag || dose_mach_gz_flag) {
        if (massoc_slct_flag | massoc_joint_flag | !massoc_cond_snplist.empty()) LOGGER.e(0, "the --dosage option can't be used in combination with the --cojo options.");
        if (dose_mach_flag) pter_gcta->read_imp_info_mach(dose_info_file);
        else if (dose_mach_gz_flag) pter_gcta->read_imp_info_mach_gz(dose_info_file);
        else if (dose_beagle_flag) pter_gcta->read_imp_info_beagle(dose_info_file);
        if (!extract_snp_file.empty()) pter_gcta->extract_snp(extract_snp_file);
        if (!exclude_snp_file.empty()) pter_gcta->exclude_snp(exclude_snp_file);
        if (!extract_snp_name.empty()) pter_gcta->extract_single_snp(extract_snp_name);
        if (!exclude_snp_name.empty()) pter_gcta->exclude_single_snp(exclude_snp_name);
        if (extract_chr_start > 0) LOGGER << "Warning: the option --chr, --autosome or --nonautosome is inactive for dosage data." << endl;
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
        else if (LD_prune_rsq>-1.0) runLd(LDWorkflow::Operation::Prune);
        else if (ld_score_flag){
                if(ld_score_multi_file.empty()) runLd(LDWorkflow::Operation::MeanRsq);
                else runLd(LDWorkflow::Operation::MultiSet);
        }
        else if (ld_max_rsq_flag) runLd(LDWorkflow::Operation::MaxRsq);
        else if (blup_snp_flag) runSnpBlup(SNPBLUPWorkflow::Operation::Dosage);
        else if (massoc_sblup_flag) {
            COJOWorkflow::Options options = cojoOptions();
            options.operation = COJOWorkflow::Operation::Sblup;
            options.sblupLambda = massoc_sblup_fac;
            runCojo(options);
        }
        else if (simu_qt_flag || simu_cc) runSimulation();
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
    }
    else if (ld_mean_rsq_seg_flag) runLd(LDWorkflow::Operation::Region);
    else LOGGER.e(0, "no analysis has been launched by the option(s).\n");

    delete pter_gcta;
}
