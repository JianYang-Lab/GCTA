#ifndef GCTA2_GENOTYPE_DATA_H
#define GCTA2_GENOTYPE_DATA_H

#include <Eigen/Dense>

#include <fstream>
#include <map>
#include <string>
#include <vector>

using namespace Eigen;
using namespace std;

#ifdef SINGLE_PRECISION
typedef MatrixXf eigenMatrix;
typedef VectorXf eigenVector;
#else
typedef MatrixXd eigenMatrix;
typedef VectorXd eigenVector;
#endif

// Owns the legacy PLINK and dosage sample/marker state and the operations that
// read, filter, recode and write it. Analysis workflows share this implementation
// rather than forwarding through the legacy gcta data holder.
class GenotypeData {
public:
    GenotypeData(int autosomeNum, double rmLdCutoff, string outputPrefix);
    GenotypeData(GenotypeData &&) = default;
    virtual ~GenotypeData() = default;

    void read_famfile(string famfile);
    void read_bimfile(string bimfile);
    void read_LD_target_SNPs(string snplistfile);
    void read_bedfile(string bedfile);
    vector<string> read_bfile_list(string bfile_list);
    void read_multi_famfiles(vector<string> multi_bfiles);
    void read_multi_bimfiles(vector<string> multi_bfiles);
    void read_multi_bedfiles(vector<string> multi_bfiles);
    void read_imp_info_mach_gz(string zinfofile);
    void read_imp_info_mach(string infofile);
    void read_imp_dose_mach_gz(string zdosefile, string kp_indi_file, string rm_indi_file, string blup_indi_file);
    void read_imp_dose_mach(string dosefile, string kp_indi_file, string rm_indi_file, string blup_indi_file);
    void read_imp_info_beagle(string zinfofile);
    void read_imp_dose_beagle(string zdosefile, string kp_indi_file, string rm_indi_file, string blup_indi_file);
    void update_ref_A(string ref_A_file);
    void update_impRsq(string zinfofile);
    void update_freq(string freq);
    void save_freq(bool ssq_flag);
    void extract_snp(string snplistfile);
    void extract_single_snp(string snpname);
    void extract_region_snp(string snpname, int wind_size);
    void extract_region_bp(int chr, int bp, int wind_size);
    void exclude_snp(string snplistfile);
    void exclude_single_snp(string snpname);
    void exclude_region_snp(string snpname, int wind_size);
    void exclude_region_bp(int chr, int bp, int wind_size);
    void extract_chr(int chr_start, int chr_end);
    void filter_snp_maf(double maf);
    void filter_snp_max_maf(double max_maf);
    void filter_impRsq(double rsq_cutoff);
    void keep_indi(string indi_list_file);
    void remove_indi(string indi_list_file);
    void update_sex(string sex_file);
    void read_indi_blup(string blup_indi_file);
    void save_XMat(bool miss_with_mu, bool std);
    void save_plink();
    void dose2bed();
    void enable_grm_bin_flag();
    void make_grm_mkl(bool inbred);

protected:
    // GWAS summary statistics matched to the retained markers, in include order.
    struct SummaryStatistics {
        eigenVector frequency;   // summary allele frequency (legacy _freq)
        eigenVector beta;        // marginal effect (_beta)
        eigenVector betaSe;      // (_beta_se)
        eigenVector chisq;       // (_chisq)
        eigenVector pvalue;      // (_pval)
        eigenVector originalN;   // reported sample size (_N_o)
        eigenVector Nd;          // derived per-SNP sample size (_Nd)
        eigenVector MSX;         // SNP genotype variance (_MSX)
        eigenVector MSXB;        // genotype variance from the reference sample (_MSX_B)
        double Vp = 0.0;         // phenotypic variance (_jma_Vp)
        double Ve = 0.0;         // residual variance (_jma_Ve)
        double GC = -1.0;        // genomic inflation factor (_GC_val)
    };
    void read_summary_statistics(string metafile, bool GC, double GC_val, double frequency_threshold, SummaryStatistics &statistics);
    void init_summary_statistics(string metafile, bool GC, double GC_val, double frequency_threshold, bool actual_genotypes, SummaryStatistics &statistics);

    void init_keep();
    void init_include();
    void get_rsnp(vector<int> &rsnp);
    void get_rindi(vector<int> &rindi);
    void update_bim(vector<int> &rsnp);
    void update_fam(vector<int> &rindi);
    void update_include(vector<int> chr_buf, vector<string> snpid_buf, vector<double> gd_buf, vector<int> bp_buf, vector<string> a1_buf, vector<string> a2_buf, int file_indx);
    void update_keep(vector<string> fid_buf, vector<string> pid_buf, vector<string> fa_id_buf, vector<string> mo_id_buf, vector<int> sex_buf, vector<double> pheno_buf, string famfile);
    void update_id_map_kp(const vector<string> &id_list, map<string, int> &id_map, vector<int> &keep);
    void update_id_map_rm(const vector<string> &id_list, map<string, int> &id_map, vector<int> &keep);
    void read_snplist(string snplistfile, vector<string> &snplist, string msg = "SNPs");
    void read_snp_sets(string snpset_file, vector<string> &set_name, vector<vector<string>> &snpset);
    void read_indi_list(string indi_list_file, vector<string> &indi_list);
    int read_fac(ifstream &ifstrm, vector<string> &ID, vector<vector<string>> &fac);
    void read_subpopu(string filename, vector<string> &subpopu, vector<string> &subpopu_name);

    bool make_XMat(MatrixXf &X);
    bool make_XMat_d(MatrixXf &X);
    void std_XMat(MatrixXf &X, eigenVector &sd_SNP, bool grm_xchr_flag, bool miss_with_mu, bool divid_by_std);
    void std_XMat_d(MatrixXf &X, eigenVector &sd_SNP, bool miss_with_mu, bool divid_by_std);
    void std_XMat_subpopu(string subpopu_file, MatrixXf &X, eigenVector &sd_SNP, bool grm_xchr_flag, bool miss_with_mu, bool divid_by_std);
    void makex_eigenVector(int j, eigenVector &x, bool resize = true, bool minus_2p = false);
    void makex_eigenVector_std(int j, eigenVector &x, bool resize = true, double snp_std = 1.0);
    bool make_XMat_subset(MatrixXf &X, vector<int> &snp_indx, bool divid_by_std);
    bool make_XMat_d_subset(MatrixXf &X, vector<int> &snp_indx, bool divid_by_std);
    void calcu_mu(bool ssq_flag = false);
    void check_autosome();
    void check_chrX();
    void check_sex();

    void make_XMat_mkl(float *X);
    void std_XMat_mkl(float *X, vector<double> &sd_SNP, bool miss_with_mu = false);

    int read_grm_id(string grm_file, vector<string> &grm_id, bool out_id_log, bool read_id_only);
    void read_grm(string grm_file, vector<string> &grm_id, bool out_id_log = true, bool read_id_only = false, bool dont_read_N = false);
    void read_grm_filenames(string merge_grm_file, vector<string> &grm_files, bool out_log = true);
    void rm_cor_indi(double grm_cutoff);
    void adj_grm(double adj_grm_fac);
    void dc(int dosage_compen);

    template<typename ElemType>
    void makex(int j, vector<ElemType> &x, bool minus_2p = false) {
        x.resize(_keep.size());
        for (int i = 0; i < static_cast<int>(_keep.size()); i++) {
            if (!_snp_1[_include[j]][_keep[i]] || _snp_2[_include[j]][_keep[i]]) {
                if (_allele1[_include[j]] == _ref_A[_include[j]]) x[i] = (_snp_1[_include[j]][_keep[i]] + _snp_2[_include[j]][_keep[i]]);
                else x[i] = 2.0 - (_snp_1[_include[j]][_keep[i]] + _snp_2[_include[j]][_keep[i]]);
            } else x[i] = _mu[_include[j]];
            if (minus_2p) x[i] -= _mu[_include[j]];
        }
    }

    int _autosome_num;
    vector<int> _chr;
    vector<string> _snp_name;
    map<string, int> _snp_name_map;
    map<string, string> _snp_name_per_chr;
    vector<double> _genet_dst;
    vector<int> _bp;
    vector<string> _allele1;
    vector<string> _allele2;
    vector<string> _ref_A;
    vector<string> _other_A;
    int _snp_num;
    vector<int> _include;
    vector<string> _ld_target_snp;

    vector<string> _fid;
    vector<string> _pid;
    map<string, int> _id_map;
    vector<string> _fa_id;
    vector<string> _mo_id;
    vector<int> _sex;
    vector<double> _pheno;
    int _indi_num;
    vector<int> _keep;
    eigenMatrix _varcmp_Py;

    vector<vector<bool>> _snp_1;
    vector<vector<bool>> _snp_2;

    bool _dosage_flag;
    vector<vector<float>> _geno_dose;
    vector<double> _impRsq;

    MatrixXf _geno;
    double _rm_ld_cutoff;
    vector<double> _mu;
    string _out;

    MatrixXf _grm_N;
    eigenMatrix _grm;
    bool _grm_bin_flag;
    bool _within_family;

    float *_grm_mkl;
    float *_geno_mkl;
};

#endif
