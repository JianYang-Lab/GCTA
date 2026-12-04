#pragma once

#include <Eigen/Dense>

#include <fstream>
#include <map>
#include <string>
#include <vector>

#ifdef SINGLE_PRECISION
using EigenMatrix = Eigen::MatrixXf;
using EigenVector = Eigen::VectorXf;
#else
using EigenMatrix = Eigen::MatrixXd;
using EigenVector = Eigen::VectorXd;
#endif

// Owns the legacy PLINK and dosage sample/marker state and the operations that
// read, filter, recode and write it. Analysis workflows share this implementation
// rather than forwarding through the legacy gcta data holder.
class GenotypeData {
  public:
    GenotypeData(int autosome_num, double rm_ld_cutoff, std::string output_prefix);
    GenotypeData(GenotypeData&&) = default;
    virtual ~GenotypeData() = default;

    void read_famfile(std::string famfile);
    void read_bimfile(std::string bimfile);
    void read_ld_target_snps(std::string snplistfile);
    void read_bedfile(std::string bedfile);
    std::vector<std::string> read_bfile_list(std::string bfile_list);
    void read_multi_famfiles(std::vector<std::string> multi_bfiles);
    void read_multi_bimfiles(std::vector<std::string> multi_bfiles);
    void read_multi_bedfiles(std::vector<std::string> multi_bfiles);
    void read_imp_info_mach_gz(std::string zinfofile);
    void read_imp_info_mach(std::string infofile);
    void read_imp_dose_mach_gz(std::string zdosefile, std::string kp_indi_file, std::string rm_indi_file, std::string blup_indi_file);
    void read_imp_dose_mach(std::string dosefile, std::string kp_indi_file, std::string rm_indi_file, std::string blup_indi_file);
    void read_imp_info_beagle(std::string zinfofile);
    void read_imp_dose_beagle(std::string zdosefile, std::string kp_indi_file, std::string rm_indi_file, std::string blup_indi_file);
    void update_ref_a(std::string ref_a_file);
    void update_imp_rsq(std::string zinfofile);
    void update_freq(std::string freq);
    void save_freq(bool ssq_flag);
    void extract_snp(std::string snplistfile);
    void extract_single_snp(std::string snpname);
    void extract_region_snp(std::string snpname, int wind_size);
    void extract_region_bp(int chr, int bp, int wind_size);
    void exclude_snp(std::string snplistfile);
    void exclude_single_snp(std::string snpname);
    void exclude_region_snp(std::string snpname, int wind_size);
    void exclude_region_bp(int chr, int bp, int wind_size);
    void extract_chr(int chr_start, int chr_end);
    void filter_snp_maf(double maf);
    void filter_snp_max_maf(double max_maf);
    void filter_imp_rsq(double rsq_cutoff);
    void keep_indi(std::string indi_list_file);
    void remove_indi(std::string indi_list_file);
    void update_sex(std::string sex_file);
    void read_indi_blup(std::string blup_indi_file);
    void save_x_mat(bool miss_with_mu, bool std);
    void save_plink();
    void dose2bed();
    void enable_grm_bin_flag();
    void make_grm_mkl(bool inbred);

  protected:
    // GWAS summary statistics matched to the retained markers, in include order.
    struct SummaryStatistics {
        EigenVector frequency_;                   // summary allele frequency (legacy _freq)
        EigenVector beta_;                        // marginal effect (_beta)
        EigenVector beta_se_;                     // (_beta_se)
        EigenVector chisq_;                       // (_chisq)
        EigenVector pvalue_;                      // (_pval)
        EigenVector original_n_;                  // reported sample size (_N_o)
        EigenVector nd_;                          // derived per-SNP sample size (_Nd)
        EigenVector genotype_variance_;           // SNP genotype variance (_MSX)
        EigenVector reference_genotype_variance_; // genotype variance from the reference sample (_MSX_B)
        double phenotypic_variance_ = 0.0;        // phenotypic variance (_jma_Vp)
        double residual_variance_ = 0.0;          // residual variance (_jma_Ve)
        double gc_ = -1.0;                        // genomic inflation factor (_GC_val)
    };
    void read_summary_statistics(std::string metafile, bool gc, double gc_val, double frequency_threshold, SummaryStatistics& statistics);
    void init_summary_statistics(std::string metafile, bool gc, double gc_val, double frequency_threshold, bool actual_genotypes, SummaryStatistics& statistics);

    void init_keep();
    void init_include();
    void get_rsnp(std::vector<int>& rsnp);
    void get_rindi(std::vector<int>& rindi);
    void update_bim(std::vector<int>& rsnp);
    void update_fam(std::vector<int>& rindi);
    void update_include(std::vector<int> chr_buf, std::vector<std::string> snpid_buf, std::vector<double> gd_buf, std::vector<int> bp_buf, std::vector<std::string> a1_buf, std::vector<std::string> a2_buf, int file_indx);
    void update_keep(std::vector<std::string> fid_buf, std::vector<std::string> pid_buf, std::vector<std::string> fa_id_buf, std::vector<std::string> mo_id_buf, std::vector<int> sex_buf, std::vector<double> pheno_buf, std::string famfile);
    void update_id_map_kp(const std::vector<std::string>& id_list, std::map<std::string, int>& id_map, std::vector<int>& keep);
    void update_id_map_rm(const std::vector<std::string>& id_list, std::map<std::string, int>& id_map, std::vector<int>& keep);
    void read_snplist(std::string snplistfile, std::vector<std::string>& snplist, std::string msg = "SNPs");
    void read_snp_sets(std::string snpset_file, std::vector<std::string>& set_name, std::vector<std::vector<std::string>>& snpset);
    void read_indi_list(std::string indi_list_file, std::vector<std::string>& indi_list);
    int read_fac(std::ifstream& ifstrm, std::vector<std::string>& id, std::vector<std::vector<std::string>>& fac);
    void read_subpopu(std::string filename, std::vector<std::string>& subpopu, std::vector<std::string>& subpopu_name);

    bool make_x_mat(Eigen::MatrixXf& genotypes);
    bool make_x_mat_d(Eigen::MatrixXf& genotypes);
    void std_x_mat(Eigen::MatrixXf& genotypes, EigenVector& sd_snp, bool grm_xchr_flag, bool miss_with_mu, bool divid_by_std);
    void std_x_mat_d(Eigen::MatrixXf& genotypes, EigenVector& sd_snp, bool miss_with_mu, bool divid_by_std);
    void std_x_mat_subpopu(std::string subpopu_file, Eigen::MatrixXf& genotypes, EigenVector& sd_snp, bool grm_xchr_flag, bool miss_with_mu, bool divid_by_std);
    void makex_eigen_vector(int j, EigenVector& snp_genotypes, bool resize = true, bool minus_2p = false);
    void makex_eigen_vector_std(int j, EigenVector& snp_genotypes, bool resize = true, double snp_std = 1.0);
    bool make_x_mat_subset(Eigen::MatrixXf& genotypes, std::vector<int>& snp_indx, bool divid_by_std);
    bool make_x_mat_d_subset(Eigen::MatrixXf& genotypes, std::vector<int>& snp_indx, bool divid_by_std);
    void calcu_mu(bool ssq_flag = false);
    void check_autosome();
    void check_chr_x();
    void check_sex();

    void make_x_mat_mkl(float* genotypes);
    void std_x_mat_mkl(float* genotypes, std::vector<double>& sd_snp, bool miss_with_mu = false);

    int read_grm_id(std::string grm_file, std::vector<std::string>& grm_id, bool out_id_log, bool read_id_only);
    void read_grm(std::string grm_file, std::vector<std::string>& grm_id, bool out_id_log = true, bool read_id_only = false, bool dont_read_n = false);
    void read_grm_filenames(std::string merge_grm_file, std::vector<std::string>& grm_files, bool out_log = true);

    template <typename ElemType>
    void makex(int j, std::vector<ElemType>& snp_genotypes, bool minus_2p = false) {
        snp_genotypes.resize(keep_.size());
        for (std::size_t i = 0; i < keep_.size(); i++) {
            if (!snp_1_[include_[j]][keep_[i]] || snp_2_[include_[j]][keep_[i]]) {
                if (allele1_[include_[j]] == ref_a_[include_[j]]) snp_genotypes[i] = (snp_1_[include_[j]][keep_[i]] + snp_2_[include_[j]][keep_[i]]);
                else snp_genotypes[i] = 2.0 - (snp_1_[include_[j]][keep_[i]] + snp_2_[include_[j]][keep_[i]]);
            } else snp_genotypes[i] = mu_[include_[j]];
            if (minus_2p) snp_genotypes[i] -= mu_[include_[j]];
        }
    }

    int autosome_num_;
    std::vector<int> chr_;
    std::vector<std::string> snp_name_;
    std::map<std::string, int> snp_name_map_;
    std::map<std::string, std::string> snp_name_per_chr_;
    std::vector<double> genet_dst_;
    std::vector<int> bp_;
    std::vector<std::string> allele1_;
    std::vector<std::string> allele2_;
    std::vector<std::string> ref_a_;
    std::vector<std::string> other_a_;
    int snp_num_;
    std::vector<int> include_;
    std::vector<std::string> ld_target_snp_;

    std::vector<std::string> fid_;
    std::vector<std::string> pid_;
    std::map<std::string, int> id_map_;
    std::vector<std::string> fa_id_;
    std::vector<std::string> mo_id_;
    std::vector<int> sex_;
    std::vector<double> pheno_;
    int indi_num_;
    std::vector<int> keep_;
    EigenMatrix varcmp_py_;

    std::vector<std::vector<bool>> snp_1_;
    std::vector<std::vector<bool>> snp_2_;

    bool dosage_flag_;
    std::vector<std::vector<float>> geno_dose_;
    std::vector<double> imp_rsq_;

    Eigen::MatrixXf geno_;
    double rm_ld_cutoff_;
    std::vector<double> mu_;
    std::string out_;

    Eigen::MatrixXf grm_n_;
    EigenMatrix grm_;
    bool grm_bin_flag_;
    bool within_family_;

    float* grm_mkl_;
    float* geno_mkl_;
};
