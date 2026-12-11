/*
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * Implementations of functions for data management
 *
 * 2010 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */

#include "data/individual/GenotypeData.h"

#include "analysis/population/Population.h"
#include "analysis/reml/REMLDesign.h"
#include "analysis/reml/REMLInput.h"
#include "analysis/reml/REMLSampleLayout.h"
#include "analysis/reml/SNPBLUP.h"

#include "data/individual/GenotypeMatrix.h"
#include "data/individual/GenotypeVector.h"
#include "data/individual/IdMap.h"
#include "data/individual/MultiFileMerge.h"
#include "data/individual/SnpFilter.h"
#include "data/individual/SnpSet.h"
#include "data/individual/formats/AnnotationFile.h"
#include "data/individual/formats/BedFile.h"
#include "data/individual/formats/BimFile.h"
#include "data/individual/formats/DosageMap.h"
#include "data/individual/formats/FamFile.h"
#include "data/individual/formats/GenotypeTextWriter.h"
#include "data/individual/formats/IdList.h"
#include "data/individual/formats/PlinkWriter.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"
#include "infra/vector_utils.h"
#include "infra/GzipInputStream.h"

#include <Eigen/Dense>

#include <algorithm>
#include <charconv>
#include <cstddef>
#include <fstream>
#include <ios>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

GenotypeData::GenotypeData(int autosome_num, double rm_ld_cutoff, std::string output_prefix) {
    autosome_num_ = autosome_num;
    rm_ld_cutoff_ = rm_ld_cutoff;
    out_ = std::move(output_prefix);
    dosage_flag_ = false;
    grm_bin_flag_ = false;
    within_family_ = false;
    grm_mkl_ = nullptr;
    geno_mkl_ = nullptr;
}

void GenotypeData::check_autosome() {
    for (int index : include_) {
        if (chr_[index] > autosome_num_) LOGGER.e(0, "this option is for the autosomal SNPs only. Please check the option --autosome.");
    }
}

void GenotypeData::check_chr_x() {
    for (int index : include_) {
        if (chr_[index] != (autosome_num_ + 1)) LOGGER.e(0, "this option is for SNPs on the X chromosome only.");
    }
}

void GenotypeData::check_sex() {
    for (int index : keep_) {
        if (sex_[index] != 1 && sex_[index] != 2) LOGGER.e(0, "sex information of the individual \"" + fid_[index] + " " + pid_[index] + "\" is missing.\nUse --update-sex option to update the sex information of the individuals.");
    }
}

void GenotypeData::read_famfile(std::string famfile) {
    std::ifstream fam(famfile.c_str());
    if (!fam) LOGGER.e(0, "cannot open the file [" + famfile + "] to read.");
    LOGGER << "Reading PLINK FAM file from [" + famfile + "]." << std::endl;

    fam_file::Records records = fam_file::read_token_fam(fam);
    fid_ = std::move(records.family_ids_);
    pid_ = std::move(records.individual_ids_);
    fa_id_ = std::move(records.father_ids_);
    mo_id_ = std::move(records.mother_ids_);
    sex_ = std::move(records.sexes_);
    pheno_ = std::move(records.phenotypes_);
    fam.clear();
    fam.close();
    indi_num_ = fid_.size();
    LOGGER << indi_num_ << " individuals to be included from [" + famfile + "]." << std::endl;

    // Initialize keep_
    init_keep();
}

void GenotypeData::init_keep() {
    keep_.clear();
    keep_.resize(indi_num_);
    id_map_.clear();
    int i = 0;
    std::size_t size = 0;
    for (i = 0; i < indi_num_; i++) {
        keep_[i] = i;
        id_map_.insert(std::pair<std::string, int>(fid_[i] + ":" + pid_[i], i));
        if (size == id_map_.size()) LOGGER.e(0, "Duplicate individual ID found: \"" + fid_[i] + "\t" + pid_[i] + "\".");
        size = id_map_.size();
    }
}

void GenotypeData::read_bimfile(std::string bimfile) {
    // Read bim file: recombination rate is defined between SNP i and SNP i-1
    std::ifstream bim(bimfile.c_str());
    if (!bim) LOGGER.e(0, "cannot open the file [" + bimfile + "] to read.");
    LOGGER << "Reading PLINK BIM file from [" + bimfile + "]." << std::endl;
    bim_file::Records records = bim_file::read_token_bim(bim, bimfile);
    chr_ = std::move(records.chromosomes_);
    snp_name_ = std::move(records.snp_names_);
    genet_dst_ = std::move(records.genetic_distances_);
    bp_ = std::move(records.positions_);
    allele1_ = std::move(records.allele1_);
    allele2_ = std::move(records.allele2_);
    bim.close();
    snp_num_ = chr_.size();
    ref_a_ = allele1_;
    other_a_ = allele2_;
    LOGGER << snp_num_ << " SNPs to be included from [" + bimfile + "]." << std::endl;

    // Initialize include_
    init_include();
}

void GenotypeData::init_include() {
    include_.clear();
    include_.resize(snp_num_);
    snp_name_map_.clear();
    int i = 0, size = 0;
    for (i = 0; i < snp_num_; i++) {
        include_[i] = i;
        if (snp_name_map_.find(snp_name_[i]) != snp_name_map_.end()) {
            LOGGER << "Warning: Duplicated SNP ID \"" + snp_name_[i] + "\" ";
            std::stringstream ss;
            ss << snp_name_[i] << "_" << i + 1;
            snp_name_[i] = ss.str();
            LOGGER << "has been changed to \"" + snp_name_[i] + "\"\n.";
        }
        snp_name_map_.insert(std::pair<std::string, int>(snp_name_[i], i));
    }
}

// some code are adopted from PLINK with modifications
void GenotypeData::read_bedfile(std::string bedfile) {
    int i = 0;

    // Flag for reading individuals and SNPs
    std::vector<int> rindi, rsnp;
    get_rindi(rindi);
    get_rsnp(rsnp);

    if (include_.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    if (keep_.size() == 0) LOGGER.e(0, "no individual is retained for analysis.");

    // Read bed file
    std::fstream bit(bedfile.c_str(), std::ios::in | std::ios::binary);
    if (!bit) LOGGER.e(0, "cannot open the file [" + bedfile + "] to read.");
    LOGGER << "Reading PLINK BED file from [" + bedfile + "] in SNP-major format ..." << std::endl;
    char ch;
    for (i = 0; i < 3; i++) bit.read(&ch, 1); // skip the first three bytes
    bed_file::Planes planes;
    if (!bed_file::read_snp_major(bit, snp_num_, indi_num_, rsnp, rindi, include_.size(), keep_.size(), planes))
        LOGGER.e(0, "problem with the BED file ... has the FAM/BIM file been changed?");
    snp_1_ = std::move(planes.first_);
    snp_2_ = std::move(planes.second_);
    bit.clear();
    bit.close();
    LOGGER << "Genotype data for " << keep_.size() << " individuals and " << include_.size() << " SNPs to be included from [" + bedfile + "]." << std::endl;

    update_fam(rindi);
    update_bim(rsnp);
}

void GenotypeData::get_rsnp(std::vector<int>& rsnp) {
    rsnp = membership_mask(snp_name_, snp_name_map_);
}

void GenotypeData::get_rindi(std::vector<int>& rindi) {
    rindi.clear();
    rindi.resize(indi_num_);
    for (int i = 0; i < indi_num_; i++) {
        if (id_map_.find(fid_[i] + ":" + pid_[i]) != id_map_.end()) rindi[i] = 1;
        else rindi[i] = 0;
    }
}

void GenotypeData::update_bim(std::vector<int>& rsnp) {
    int i = 0;

    // update bim information
    std::vector<int> chr_buf, bp_buf;
    std::vector<std::string> a1_buf, a2_buf, ref_a_buf, other_a_buf;
    std::vector<std::string> snp_name_buf;
    std::vector<double> genet_dst_buf, imp_rsq_buf;
    for (i = 0; i < snp_num_; i++) {
        if (!rsnp[i]) continue;
        chr_buf.push_back(chr_[i]);
        snp_name_buf.push_back(snp_name_[i]);
        genet_dst_buf.push_back(genet_dst_[i]);
        bp_buf.push_back(bp_[i]);
        a1_buf.push_back(allele1_[i]);
        a2_buf.push_back(allele2_[i]);
        ref_a_buf.push_back(ref_a_[i]);
        other_a_buf.push_back(other_a_[i]);
        if (imp_rsq_.size() > 0) imp_rsq_buf.push_back(imp_rsq_[i]);
    }
    chr_.clear();
    snp_name_.clear();
    genet_dst_.clear();
    bp_.clear();
    allele1_.clear();
    allele2_.clear();
    ref_a_.clear();
    other_a_.clear();
    imp_rsq_.clear();
    chr_ = chr_buf;
    snp_name_ = snp_name_buf;
    genet_dst_ = genet_dst_buf;
    bp_ = bp_buf;
    allele1_ = a1_buf;
    allele2_ = a2_buf;
    ref_a_ = ref_a_buf;
    other_a_ = other_a_buf;
    imp_rsq_ = imp_rsq_buf;
    snp_num_ = chr_.size();
    include_.clear();
    include_.resize(snp_num_);
    snp_name_map_.clear();

    for (i = 0; i < snp_num_; i++) {
        include_[i] = i;
        snp_name_map_.insert(std::pair<std::string, int>(snp_name_[i], i));
    }
}

void GenotypeData::update_fam(std::vector<int>& rindi) {
    // update fam information
    int i = 0;
    std::vector<std::string> fid_buf, pid_buf, fa_id_buf, mo_id_buf;
    std::vector<int> sex_buf;
    std::vector<double> pheno_buf;
    for (i = 0; i < indi_num_; i++) {
        if (!rindi[i]) continue;
        fid_buf.push_back(fid_[i]);
        pid_buf.push_back(pid_[i]);
        fa_id_buf.push_back(fa_id_[i]);
        mo_id_buf.push_back(mo_id_[i]);
        sex_buf.push_back(sex_[i]);
        pheno_buf.push_back(pheno_[i]);
    }
    fid_.clear();
    pid_.clear();
    fa_id_.clear();
    mo_id_.clear();
    sex_.clear();
    pheno_.clear();
    fid_ = fid_buf;
    pid_ = pid_buf;
    fa_id_ = fa_id_buf;
    mo_id_ = mo_id_buf;
    sex_ = sex_buf;
    pheno_ = pheno_buf;

    indi_num_ = fid_.size();
    keep_.clear();
    keep_.resize(indi_num_);
    id_map_.clear();
    for (i = 0; i < indi_num_; i++) {
        keep_[i] = i;
        id_map_.insert(std::pair<std::string, int>(fid_[i] + ":" + pid_[i], i));
    }
}

// Read the multiple bfiles
std::vector<std::string> GenotypeData::read_bfile_list(std::string bfile_list) {
    std::ifstream bin_list(bfile_list.c_str());
    if (!bin_list)
        LOGGER.e(0, "cannot open the file [" + bfile_list + "] to read.");
    std::vector<std::string> multi_bfiles = id_list::read_file_prefixes(bin_list);
    bin_list.close();

    LOGGER.i(0, "There are " + std::to_string(multi_bfiles.size()) + " PLINK genotype files specified in [" + bfile_list + "].");
    return (multi_bfiles);
}

void read_single_famfile(std::string famfile, std::vector<std::string>& fid, std::vector<std::string>& pid, std::vector<std::string>& fa_id, std::vector<std::string>& mo_id, std::vector<int>& sex, std::vector<double>& pheno, bool msg_flag) {
    std::ifstream fam(famfile.c_str());
    if (!fam) LOGGER.e(0, "cannot open the file [" + famfile + "] to read.");
    if (msg_flag) LOGGER.i(0, "Reading PLINK FAM file from [" + famfile + "].");

    fam_file::Records records = fam_file::read_token_fam(fam);
    fid = std::move(records.family_ids_);
    pid = std::move(records.individual_ids_);
    fa_id = std::move(records.father_ids_);
    mo_id = std::move(records.mother_ids_);
    sex = std::move(records.sexes_);
    pheno = std::move(records.phenotypes_);
    fam.clear();
    fam.close();

    if (msg_flag) {
        int indi_num = fid.size();
        LOGGER.i(0, std::to_string(indi_num) + " individuals to be included from [" + famfile + "].");
    }
}

void GenotypeData::read_multi_famfiles(std::vector<std::string> multi_bfiles) {
    LOGGER.i(0, "\nReading the PLINK FAM files ....");

    int i = 0, nindi_buf = 0, nbfiles = multi_bfiles.size();
    std::string famfile = "";
    std::vector<std::string> tfid, tpid, tfa_id, tmo_id;
    std::vector<int> tsex;
    std::vector<double> tpheno;

    fid_.clear();
    pid_.clear();
    fa_id_.clear();
    mo_id_.clear();
    sex_.clear();
    pheno_.clear();
    for (i = 0; i < nbfiles; i++) {
        famfile = multi_bfiles[i] + ".fam";
        // Read the fam file
        read_single_famfile(famfile, tfid, tpid, tfa_id, tmo_id, tsex, tpheno, false);
        // Individual ID
        update_keep(tfid, tpid, tfa_id, tmo_id, tsex, tpheno, famfile);
    }

    // Sample size
    indi_num_ = fid_.size();

    LOGGER.i(0, std::to_string(indi_num_) + " individuals have been included from the PLINK FAM files.");
}

void GenotypeData::update_keep(std::vector<std::string> fid_buf, std::vector<std::string> pid_buf, std::vector<std::string> fa_id_buf, std::vector<std::string> mo_id_buf, std::vector<int> sex_buf, std::vector<double> pheno_buf, std::string famfile) {
    multi_file_merge::FamRecords records{fid_buf, pid_buf, fa_id_buf, mo_id_buf, sex_buf, pheno_buf};
    multi_file_merge::FamRecords merged{fid_, pid_, fa_id_, mo_id_, sex_, pheno_};
    multi_file_merge::update_keep(records, famfile, merged, id_map_, keep_);
    fid_ = std::move(merged.fid_);
    pid_ = std::move(merged.pid_);
    fa_id_ = std::move(merged.fa_id_);
    mo_id_ = std::move(merged.mo_id_);
    sex_ = std::move(merged.sex_);
    pheno_ = std::move(merged.pheno_);
}

void GenotypeData::update_include(std::vector<int> chr_buf, std::vector<std::string> snpid_buf, std::vector<double> gd_buf, std::vector<int> bp_buf, std::vector<std::string> a1_buf, std::vector<std::string> a2_buf, int file_indx) {
    multi_file_merge::BimRecords records{chr_buf, snpid_buf, gd_buf, bp_buf, a1_buf, a2_buf};
    multi_file_merge::BimRecords merged{chr_, snp_name_, genet_dst_, bp_, allele1_, allele2_};
    multi_file_merge::update_include(records, file_indx, snp_name_per_chr_, merged);
    chr_ = std::move(merged.chr_);
    snp_name_ = std::move(merged.snp_id_);
    genet_dst_ = std::move(merged.genet_dst_);
    bp_ = std::move(merged.bp_);
    allele1_ = std::move(merged.allele1_);
    allele2_ = std::move(merged.allele2_);
    snpid_buf = std::move(records.snp_id_);
}

void read_single_bimfile(std::string bimfile, std::vector<int>& chr, std::vector<std::string>& snp_name, std::vector<double>& genet_dst, std::vector<int>& bp, std::vector<std::string>& allele1, std::vector<std::string>& allele2, bool msg_flag) {
    // Read bim file: recombination rate is defined between SNP i and SNP i-1
    int int_token = 0;
    std::string text_token = "0";
    double double_token = 0.0;
    std::string str_buf;
    std::ifstream bim(bimfile.c_str());
    if (!bim) LOGGER.e(0, "cannot open the file [" + bimfile + "] to read.");
    if (msg_flag) LOGGER.i(0, "Reading PLINK BIM file from [" + bimfile + "].");

    chr.clear();
    snp_name.clear();
    genet_dst.clear();
    bp.clear();
    allele1.clear();
    allele2.clear();
    std::string chr_token;
    while (bim >> chr_token) {
        const auto parsed = std::from_chars(chr_token.data(), chr_token.data() + chr_token.size(), int_token);
        if (parsed.ec != std::errc() || parsed.ptr != chr_token.data() + chr_token.size()) {
            LOGGER.e(0, "non-numeric chromosome '" + chr_token + "' at entry " +
                            std::to_string(chr.size() + 1) + " of [" + bimfile +
                            "]: recode X/Y/MT chromosomes to numeric codes (for example 23, 24, 25)");
        }
        chr.push_back(int_token);
        bim >> str_buf;
        snp_name.push_back(str_buf);
        bim >> double_token;
        genet_dst.push_back(double_token);
        bim >> int_token;
        bp.push_back(int_token);
        bim >> text_token;
        to_upper(text_token);
        allele1.push_back(text_token);
        bim >> text_token;
        to_upper(text_token);
        allele2.push_back(text_token);
    }
    bim.close();

    if (msg_flag) {
        int snp_num = chr.size();
        LOGGER.i(0, std::to_string(snp_num) + " SNPs to be included from [" + bimfile + "].");
    }
}

void GenotypeData::read_multi_bimfiles(std::vector<std::string> multi_bfiles) {
    LOGGER.i(0, "Reading the PLINK BIM files ...");

    int i = 0, nbfiles = multi_bfiles.size();
    std::string bimfile = "";
    std::vector<std::string> tsnp_name, tallele1, tallele2;
    std::vector<int> tchr, tbp;
    std::vector<double> tgenet_dst;

    snp_name_per_chr_.clear();
    for (i = 0; i < nbfiles; i++) {
        bimfile = multi_bfiles[i] + ".bim";
        read_single_bimfile(bimfile, tchr, tsnp_name, tgenet_dst, tbp, tallele1, tallele2, false);
        update_include(tchr, tsnp_name, tgenet_dst, tbp, tallele1, tallele2, i);
    }

    // Initialize the variables
    snp_num_ = snp_name_.size();
    include_.clear();
    include_.resize(snp_num_);
    for (i = 0; i < snp_num_; i++) {
        snp_name_map_.insert(std::pair<std::string, int>(snp_name_[i], i));
        include_[i] = i;
    }
    ref_a_ = allele1_;
    other_a_ = allele2_;

    LOGGER.i(0, std::to_string(snp_num_) + " SNPs to be included from PLINK BIM files.");
}

// Read multiple .bed files
void update_id_chr_map(std::map<std::string, std::string>& chr_map, std::map<std::string, int> id_map) {
    multi_file_merge::prune_chr_map(chr_map, id_map);
}

void retrieve_snp(std::map<std::string, std::string> snp_chr_map, std::map<std::string, int> snp_id_map, std::vector<std::vector<std::pair<int, int>>>& rsnp, int nbfiles) {
    multi_file_merge::retrieve_snp(snp_chr_map, snp_id_map, rsnp, nbfiles);
}

void read_single_bedfile(std::string bedfile, std::vector<std::pair<int, int>> rsnp, std::vector<int> rindi, BitRows& snp1, BitRows& snp2, bool msg_flag) {
    int nsnp_chr = rsnp.size(), nindi_chr = rindi.size();

    // Read bed file
    std::fstream bit(bedfile.c_str(), std::ios::in | std::ios::binary);
    if (!bit) LOGGER.e(0, "cannot open the file [" + bedfile + "] to read.");
    if (msg_flag) LOGGER.i(0, "Reading PLINK BED file from [" + bedfile + "] in SNP-major format ...");

    // skip the first three bytes
    char ch;
    for (int i = 0; i < 3; i++) bit.read(&ch, 1);
    if (!bed_file::read_snp_major_indexed(bit, rsnp, rindi, snp1, snp2))
        LOGGER.e(0, "problem with the BED file ... has the FAM/BIM file been changed?");
    bit.clear();
    bit.close();

    if (msg_flag) LOGGER.i(0, "Genotype data for " + std::to_string(nindi_chr) + " individuals and " + std::to_string(nsnp_chr) + " SNPs to be included from [" + bedfile + "].");
}

void GenotypeData::read_multi_bedfiles(std::vector<std::string> multi_bfiles) {
    int i = 0, nbfiles = multi_bfiles.size();
    std::string bedfile = "";
    std::vector<std::vector<std::pair<int, int>>> rsnp;
    std::vector<int> rindi_flag, rsnp_flag;

    if (include_.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    if (keep_.size() == 0) LOGGER.e(0, "no individual is retained for analysis.");

    LOGGER.i(0, "Reading PLINK BED files ...");
    // Initialize the matrix
    snp_1_.clear();
    snp_2_.clear();
    snp_1_.resize(include_.size());
    snp_2_.resize(include_.size());
    const int num_included = static_cast<int>(include_.size());
    for (i = 0; i < num_included; i++) {
        snp_1_[i].resize(keep_.size());
        snp_2_[i].resize(keep_.size());
    }

    // Update the map to retrieve individuals and SNPs
    update_id_chr_map(snp_name_per_chr_, snp_name_map_);

    // Reset variables
    get_rindi(rindi_flag);
    get_rsnp(rsnp_flag);
    update_fam(rindi_flag);
    update_bim(rsnp_flag);

    retrieve_snp(snp_name_per_chr_, snp_name_map_, rsnp, nbfiles);

    // Read the coded genotypes
    for (i = 0; i < nbfiles; i++) {
        if (rsnp[i].size() == 0) {
            LOGGER.i(0, "Skip reading " + multi_bfiles[i] + ".bed, no SNPs retained on this chromosome.");
            continue;
        }
        bedfile = multi_bfiles[i] + ".bed";
        read_single_bedfile(bedfile, rsnp[i], rindi_flag, snp_1_, snp_2_, false);
    }

    LOGGER.i(0, "Genotype data for " + std::to_string(keep_.size()) + " individuals and " + std::to_string(include_.size()) + " SNPs have been included.");
}

void GenotypeData::read_imp_info_mach_gz(std::string zinfofile) {
    dosage_flag_ = true;

    GzipInputStream zinf;
    zinf.open(zinfofile.c_str());
    if (!zinf.is_open()) LOGGER.e(0, "cannot open the file [" + zinfofile + "] to read.");

    LOGGER << "Reading map file of the imputed dosage data from [" + zinfofile + "]." << std::endl;
    dosage_map::Mach map = dosage_map::read_mach_gz(zinf, zinfofile);
    snp_name_ = std::move(map.snp_names_);
    allele1_ = std::move(map.first_alleles_);
    allele2_ = std::move(map.second_alleles_);
    imp_rsq_ = std::move(map.rsq_);
    zinf.clear();
    zinf.close();
    snp_num_ = snp_name_.size();
    chr_.resize(snp_num_);
    bp_.resize(snp_num_);
    genet_dst_.resize(snp_num_);
    ref_a_ = allele1_;
    other_a_ = allele2_;

    // Initialize include_
    init_include();
    LOGGER << snp_num_ << " SNPs to be included from [" + zinfofile + "]." << std::endl;
}

void GenotypeData::read_imp_info_mach(std::string infofile) {
    dosage_flag_ = true;
    if (infofile.substr(infofile.length() - 3, 3) == ".gz") LOGGER.e(0, "the --dosage-mach option doesn't support .gz file any more. Please check the --dosage-mach-gz option.");

    std::ifstream inf(infofile.c_str());
    if (!inf.is_open()) LOGGER.e(0, "cannot open the file [" + infofile + "] to read.");

    LOGGER << "Reading map file of the imputed dosage data from [" + infofile + "]." << std::endl;
    dosage_map::Mach map = dosage_map::read_mach(inf, infofile);
    snp_name_ = std::move(map.snp_names_);
    allele1_ = std::move(map.first_alleles_);
    allele2_ = std::move(map.second_alleles_);
    imp_rsq_ = std::move(map.rsq_);
    inf.close();
    snp_num_ = snp_name_.size();
    chr_.resize(snp_num_);
    bp_.resize(snp_num_);
    genet_dst_.resize(snp_num_);
    ref_a_ = allele1_;
    other_a_ = allele2_;

    // Initialize include_
    init_include();
    LOGGER << snp_num_ << " SNPs to be included from [" + infofile + "]." << std::endl;
}

void GenotypeData::read_imp_dose_mach_gz(std::string zdosefile, std::string kp_indi_file, std::string rm_indi_file, std::string blup_indi_file) {
    if (include_.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");

    int i = 0;
    std::vector<int> rsnp;
    get_rsnp(rsnp);

    GzipInputStream zinf;
    zinf.open(zdosefile.c_str());
    if (!zinf.is_open()) LOGGER.e(0, "cannot open the file [" + zdosefile + "] to read.");

    const dosage_map::MachFilter filter = dosage_map::read_mach_filter(kp_indi_file, rm_indi_file, blup_indi_file);
    const bool blup_indi_flag = filter.blup_enabled_;

    LOGGER << "Reading dosage data from [" + zdosefile + "] in individual-major format (Note: may use huge RAM)." << std::endl;
    dosage_map::MachIndividuals individuals = dosage_map::read_mach_individuals(zinf, filter);
    fid_ = std::move(individuals.family_ids_);
    pid_ = std::move(individuals.individual_ids_);
    std::vector<std::string> kept_id = std::move(individuals.ids_);
    std::vector<int> kp_it = std::move(individuals.selected_);
    geno_dose_.clear();
    zinf.clear();
    zinf.close();
    LOGGER << "(Imputed dosage data for " << kp_it.size() << " individuals detected)." << std::endl;
    indi_num_ = fid_.size();

    zinf.open(zdosefile.c_str());
    geno_dose_ = dosage_map::read_mach_dosage(zinf, snp_num_, rsnp, include_.size(), kp_it).values_;
    zinf.clear();
    zinf.close();

    LOGGER << "Imputed dosage data for " << kept_id.size() << " individuals are included from [" << zdosefile << "]." << std::endl;
    fa_id_.resize(indi_num_);
    mo_id_.resize(indi_num_);
    sex_.resize(indi_num_);
    pheno_.resize(indi_num_);
    for (i = 0; i < indi_num_; i++) {
        fa_id_[i] = mo_id_[i] = "0";
        sex_[i] = -9;
        pheno_[i] = -9;
    }

    // initialize keep
    init_keep();
    update_id_map_kp(kept_id, id_map_, keep_);
    if (keep_.size() == 0) LOGGER.e(0, "no individual is retained for analysis.");

    if (blup_indi_flag) read_indi_blup(blup_indi_file);

    // update data
    update_bim(rsnp);
}

void GenotypeData::read_imp_dose_mach(std::string dosefile, std::string kp_indi_file, std::string rm_indi_file, std::string blup_indi_file) {
    if (include_.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    if (dosefile.length() >= 3 && dosefile.substr(dosefile.length() - 3, 3) == ".gz") LOGGER.e(0, "the --dosage-mach option doesn't support .gz file any more. Please check the --dosage-mach-gz option.");

    int i = 0;
    std::vector<int> rsnp;
    get_rsnp(rsnp);

    std::ifstream idose(dosefile.c_str());
    if (!idose) LOGGER.e(0, "cannot open the file [" + dosefile + "] to read.");

    const dosage_map::MachFilter filter = dosage_map::read_mach_filter(kp_indi_file, rm_indi_file, blup_indi_file);
    const bool blup_indi_flag = filter.blup_enabled_;

    LOGGER << "Reading dosage data from [" + dosefile + "] in individual-major format (Note: may use huge RAM)." << std::endl;
    dosage_map::MachIndividuals individuals = dosage_map::read_mach_individuals(idose, filter);
    fid_ = std::move(individuals.family_ids_);
    pid_ = std::move(individuals.individual_ids_);
    std::vector<std::string> kept_id = std::move(individuals.ids_);
    std::vector<int> kp_it = std::move(individuals.selected_);
    geno_dose_.clear();
    idose.close();
    LOGGER << "(Imputed dosage data for " << kp_it.size() << " individuals detected)." << std::endl;
    indi_num_ = fid_.size();

    idose.open(dosefile.c_str());
    geno_dose_ = dosage_map::read_mach_dosage(idose, snp_num_, rsnp, include_.size(), kp_it).values_;
    idose.close();

    LOGGER << "Imputed dosage data for " << kept_id.size() << " individuals are included from [" << dosefile << "]." << std::endl;
    fa_id_.resize(indi_num_);
    mo_id_.resize(indi_num_);
    sex_.resize(indi_num_);
    pheno_.resize(indi_num_);
    for (i = 0; i < indi_num_; i++) {
        fa_id_[i] = mo_id_[i] = "0";
        sex_[i] = -9;
        pheno_[i] = -9;
    }

    // initialize keep
    init_keep();
    update_id_map_kp(kept_id, id_map_, keep_);
    if (keep_.size() == 0) LOGGER.e(0, "no individual is retained for analysis.");

    if (blup_indi_flag) read_indi_blup(blup_indi_file);

    // update data
    update_bim(rsnp);
}

void GenotypeData::read_imp_info_beagle(std::string zinfofile) {
    dosage_flag_ = true;

    GzipInputStream zinf;
    zinf.open(zinfofile.c_str());
    if (!zinf.is_open()) LOGGER.e(0, "cannot open the file [" + zinfofile + "] to read.");
    LOGGER << "Reading summary information of the imputed SNPs (BEAGLE output) ..." << std::endl;
    dosage_map::Beagle map = dosage_map::read_beagle(zinf, zinfofile);
    chr_ = std::move(map.chromosomes_);
    snp_name_ = std::move(map.snp_names_);
    bp_ = std::move(map.positions_);
    allele1_ = std::move(map.first_alleles_);
    allele2_ = std::move(map.second_alleles_);
    imp_rsq_ = std::move(map.rsq_);
    zinf.clear();
    zinf.close();
    snp_num_ = snp_name_.size();
    LOGGER << snp_num_ << " SNPs to be included from [" + zinfofile + "]." << std::endl;
    genet_dst_.resize(snp_num_);
    ref_a_ = allele1_;
    other_a_ = allele2_;

    // Initialize include_
    init_include();
}

void GenotypeData::read_imp_dose_beagle(std::string zdosefile, std::string kp_indi_file, std::string rm_indi_file, std::string blup_indi_file) {
    if (include_.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    std::vector<int> rsnp;
    get_rsnp(rsnp);

    GzipInputStream zinf;
    zinf.open(zdosefile.c_str());
    if (!zinf.is_open()) LOGGER.e(0, "cannot open the file [" + zdosefile + "] to read.");
    LOGGER << "Reading imputed dosage scores (BEAGLE output) ..." << std::endl;
    fid_ = dosage_map::read_beagle_samples(zinf);
    pid_ = fid_;
    indi_num_ = fid_.size();
    fa_id_.resize(indi_num_);
    mo_id_.resize(indi_num_);
    sex_.resize(indi_num_);
    pheno_.resize(indi_num_);
    LOGGER << indi_num_ << " individuals to be included from [" + zdosefile + "]." << std::endl;
    init_keep();
    if (!kp_indi_file.empty()) keep_indi(kp_indi_file);
    if (!blup_indi_file.empty()) read_indi_blup(blup_indi_file);
    if (!rm_indi_file.empty()) remove_indi(rm_indi_file);

    std::vector<int> rindi;
    get_rindi(rindi);
    geno_dose_ = dosage_map::read_beagle_dosage(zinf, snp_name_, rsnp, rindi, include_.size(), keep_.size());
    zinf.clear();
    zinf.close();
}

void GenotypeData::save_plink() {
    if (dosage_flag_) dose2bed();

    std::vector<plink_writer::Sample> samples(keep_.size());
    for (std::size_t i = 0; i < keep_.size(); i++) {
        const int sample = keep_[i];
        samples[i] = {fid_[sample], pid_[sample], fa_id_[sample], mo_id_[sample], sex_[sample], pheno_[sample]};
    }
    std::vector<plink_writer::Marker> markers(include_.size());
    for (std::size_t i = 0; i < include_.size(); i++) {
        const int marker = include_[i];
        markers[i] = {chr_[marker], snp_name_[marker], genet_dst_[marker], bp_[marker], allele1_[marker], allele2_[marker]};
    }
    plink_writer::Input input{samples, markers, snp_1_, snp_2_, include_, keep_};
    plink_writer::write(input, out_);
}

void GenotypeData::dose2bed() {
    plink_writer::DosageInput input{geno_dose_, include_, keep_, snp_num_, indi_num_, snp_1_, snp_2_};
    plink_writer::to_hard_call(input);
}

void GenotypeData::update_id_map_kp(const std::vector<std::string>& id_list, std::map<std::string, int>& id_map, std::vector<int>& keep) {
    keep_id_map(id_list, id_map, keep);
}

void GenotypeData::update_id_map_rm(const std::vector<std::string>& id_list, std::map<std::string, int>& id_map, std::vector<int>& keep) {
    remove_id_map(id_list, id_map, keep);
}

void GenotypeData::read_snplist(std::string snplistfile, std::vector<std::string>& snplist, std::string msg) {
    // Read snplist file
    std::ifstream i_snplist(snplistfile.c_str());
    if (!i_snplist) LOGGER.e(0, "cannot open the file [" + snplistfile + "] to read.");
    LOGGER << "Reading a list of " << msg << " from [" + snplistfile + "]." << std::endl;
    snplist = snp_set::read_name_list(i_snplist);
    i_snplist.close();
}

void GenotypeData::read_snp_sets(std::string snpset_file, std::vector<std::string>& set_name, std::vector<std::vector<std::string>>& snpset) {
    std::ifstream in_snpset(snpset_file.c_str());
    if (!in_snpset) LOGGER.e(0, "cannot open the file [" + snpset_file + "] to read.");
    LOGGER << "\nReading SNP sets from [" + snpset_file + "]." << std::endl;
    const snp_set::ParseResult result = snp_set::parse(in_snpset, snp_name_map_);
    set_name = result.set_names_;
    snpset = result.snp_sets_;
    std::vector<std::string> snp_name = result.snp_names_;
    in_snpset.close();
    update_id_map_kp(snp_name, snp_name_map_, include_);
    LOGGER << snp_name.size() << " SNPs in " << snpset.size() << " sets have been included." << std::endl;
}

void GenotypeData::read_ld_target_snps(std::string snplistfile) {
    // Read snplist file
    ld_target_snp_.clear();
    read_snplist(snplistfile, ld_target_snp_);

    int i = 0, prev_target_snp_num = ld_target_snp_.size();
    std::map<std::string, int> snp_map_buf;
    for (i = 0; i < snp_num_; i++) snp_map_buf.insert(std::pair<std::string, int>(snp_name_[i], i));
    ld_target_snp_ = snp_filter::filter_target_list(snp_map_buf, snp_name_map_, ld_target_snp_);
    include_.clear();
    for (const auto& entry : snp_name_map_) include_.push_back(entry.second);
    std::stable_sort(include_.begin(), include_.end());
    if (ld_target_snp_.size() == 0) LOGGER.e(0, "no target SNP is retained to estimate the LD structure.");
    else LOGGER << prev_target_snp_num << " target SNPs are read from [" + snplistfile + "], " << ld_target_snp_.size() << " of which exist in the data." << std::endl;
}

void GenotypeData::extract_snp(std::string snplistfile) {
    std::vector<std::string> snplist;
    read_snplist(snplistfile, snplist);
    update_id_map_kp(snplist, snp_name_map_, include_);
    LOGGER << include_.size() << " SNPs are extracted from [" + snplistfile + "]." << std::endl;
}

void GenotypeData::extract_single_snp(std::string snpname) {
    std::vector<std::string> snplist;
    snplist.push_back(snpname);
    update_id_map_kp(snplist, snp_name_map_, include_);
    if (include_.empty()) LOGGER.e(0, "cannot find the SNP [" + snpname + "] in the data.");
    else LOGGER << "Only the SNP [" + snpname + "] is included in the analysis." << std::endl;
}

void GenotypeData::extract_region_snp(std::string snpname, int wind_size) {
    LOGGER << "Extracting SNPs " << wind_size / 1000 << "kb away from the SNP [" << snpname << "] in either direction ..." << std::endl;
    auto iter = snp_name_map_.find(snpname);
    if (iter == snp_name_map_.end()) LOGGER.e(0, "cannot find the SNP [" + snpname + "] in the data.");
    std::vector<std::string> snplist = snp_filter::names_in_region(include_, chr_, bp_, snp_name_, chr_[iter->second], bp_[iter->second], wind_size);
    if (snplist.empty()) LOGGER.e(0, "no SNP found in this region.");
    update_id_map_kp(snplist, snp_name_map_, include_);
    LOGGER << include_.size() << " SNPs are extracted." << std::endl;
}

void GenotypeData::extract_region_bp(int chr, int bp, int wind_size) {
    LOGGER << "Extracting SNPs " << wind_size / 1000 << "kb away from the position [chr=" << chr << "; bp=" << bp << "] in either direction ..." << std::endl;
    std::vector<std::string> snplist = snp_filter::names_in_region(include_, chr_, bp_, snp_name_, chr, bp, wind_size);
    if (snplist.empty()) LOGGER.e(0, "no SNP found in this region.");
    update_id_map_kp(snplist, snp_name_map_, include_);
    LOGGER << include_.size() << " SNPs are extracted." << std::endl;
}

void GenotypeData::exclude_snp(std::string snplistfile) {
    std::vector<std::string> snplist;
    read_snplist(snplistfile, snplist);
    int prev_size = include_.size();
    update_id_map_rm(snplist, snp_name_map_, include_);
    LOGGER << prev_size - include_.size() << " SNPs are excluded from [" + snplistfile + "] and there are " << include_.size() << " SNPs remaining." << std::endl;
}

void GenotypeData::exclude_region_snp(std::string snpname, int wind_size) {
    LOGGER << "Excluding SNPs " << wind_size / 1000 << "kb away from the SNP [" << snpname << "] in either direction ..." << std::endl;
    auto iter = snp_name_map_.find(snpname);
    if (iter == snp_name_map_.end()) LOGGER.e(0, "cannot find the SNP [" + snpname + "] in the data.");
    std::vector<std::string> snplist = snp_filter::names_in_region(include_, chr_, bp_, snp_name_, chr_[iter->second], bp_[iter->second], wind_size);
    if (snplist.empty()) LOGGER.e(0, "no SNP found in this region.");
    update_id_map_rm(snplist, snp_name_map_, include_);
    LOGGER << include_.size() << " SNPs have been excluded." << std::endl;
}

void GenotypeData::exclude_region_bp(int chr, int bp, int wind_size) {
    LOGGER << "Excluding SNPs " << wind_size / 1000 << "kb away from the position [chr=" << chr << "; bp=" << bp << "] in either direction ..." << std::endl;
    std::vector<std::string> snplist = snp_filter::names_in_region(include_, chr_, bp_, snp_name_, chr, bp, wind_size);
    if (snplist.empty()) LOGGER.e(0, "no SNP found in this region.");
    update_id_map_rm(snplist, snp_name_map_, include_);
    LOGGER << include_.size() << " SNPs are excluded." << std::endl;
}

void GenotypeData::exclude_single_snp(std::string snpname) {
    std::vector<std::string> snplist;
    snplist.push_back(snpname);
    std::size_t include_size = include_.size();
    update_id_map_rm(snplist, snp_name_map_, include_);
    if (include_.size() == include_size) LOGGER.e(0, "cannot find the SNP [" + snpname + "] in the data.");
    else LOGGER << "The SNP [" + snpname + "] has been excluded from the analysis." << std::endl;
}

void GenotypeData::extract_chr(int chr_start, int chr_end) {
    snp_filter::Result result = snp_filter::filter_chr_range(snp_name_map_, chr_, chr_start, chr_end);
    snp_name_map_ = std::move(result.snp_name_map_);
    include_ = std::move(result.include_);
    if (chr_start != chr_end) LOGGER << include_.size() << " SNPs from chromosome " << chr_start << " to chromosome " << chr_end << " are included in the analysis." << std::endl;
    else LOGGER << include_.size() << " SNPs on chromosome " << chr_start << " are included in the analysis." << std::endl;
}

void GenotypeData::filter_snp_maf(double maf) {
    if (mu_.empty()) calcu_mu();

    LOGGER << "Filtering SNPs with MAF > " << maf << " ..." << std::endl;
    int prev_size = include_.size();
    snp_filter::Result result = snp_filter::filter_maf_min(snp_name_map_, mu_, maf);
    snp_name_map_ = std::move(result.snp_name_map_);
    include_ = std::move(result.include_);
    if (include_.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    else {
        LOGGER << "After filtering SNPs with MAF > " << maf << ", there are " << include_.size() << " SNPs (" << prev_size - include_.size() << " SNPs with MAF < " << maf << ")." << std::endl;
    }
}

void GenotypeData::filter_snp_max_maf(double max_maf) {
    if (mu_.empty()) calcu_mu();

    LOGGER << "Filtering SNPs with MAF < " << max_maf << " ..." << std::endl;
    int prev_size = include_.size();
    snp_filter::Result result = snp_filter::filter_maf_max(snp_name_map_, mu_, max_maf);
    snp_name_map_ = std::move(result.snp_name_map_);
    include_ = std::move(result.include_);
    if (include_.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    else {
        LOGGER << "After filtering SNPs with MAF < " << max_maf << ", there are " << include_.size() << " SNPs (" << prev_size - include_.size() << " SNPs with MAF > " << max_maf << ")." << std::endl;
    }
}

void GenotypeData::filter_imp_rsq(double rsq_cutoff) {
    if (imp_rsq_.empty()) {
        LOGGER << "Warning: the option --imput-rsq is inactive because GCTA can't find the imputation quality scores for the SNPs. Use the option --update-imput-rsq to input the imputation quality scores." << std::endl;
        return;
    }
    LOGGER << "Filtering SNPs with imputation Rsq > " << rsq_cutoff << " ..." << std::endl;
    std::map<std::string, int> id_map_buf(snp_name_map_);
    int prev_size = include_.size();
    dosage_map::RsqFilter filter = dosage_map::filter_rsq(id_map_buf, imp_rsq_, rsq_cutoff);
    snp_name_map_ = std::move(filter.snp_name_map_);
    include_ = std::move(filter.include_);
    LOGGER << "After filtering for imputation Rsq > " << rsq_cutoff << ", there are " << include_.size() << " SNPs (" << prev_size - include_.size() << " SNPs with imputation Rsq < " << rsq_cutoff << ")." << std::endl;
}

void GenotypeData::read_indi_list(std::string indi_list_file, std::vector<std::string>& indi_list) {
    std::ifstream i_indi_list(indi_list_file.c_str());
    if (!i_indi_list) LOGGER.e(0, "cannot open the file [" + indi_list_file + "] to read.");
    indi_list = id_list::read_individual_list(i_indi_list);
    i_indi_list.close();
}

int GenotypeData::read_fac(std::ifstream& ifstrm, std::vector<std::string>& id, std::vector<std::vector<std::string>>& fac) {
    reml_input::Rows rows;
    rows.ids_ = std::move(id);
    rows.values_ = std::move(fac);
    const int fac_num = reml_input::read_factor(ifstrm, rows);
    id = std::move(rows.ids_);
    fac = std::move(rows.values_);
    return fac_num;
}

void GenotypeData::read_subpopu(std::string filename, std::vector<std::string>& subpopu, std::vector<std::string>& subpopu_name) {
    LOGGER << "Reading sub-population information from [" + filename + "]." << std::endl;
    std::ifstream ifstream_subpopu(filename.c_str());
    if (!ifstream_subpopu) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");

    std::vector<std::string> id;
    std::vector<std::vector<std::string>> subpopu_buf;
    read_fac(ifstream_subpopu, id, subpopu_buf);
    update_id_map_kp(id, id_map_, keep_);
    LOGGER << "Sub-population information for " << keep_.size() << " individuals matched to the genotype data." << std::endl;

    population::SubpopulationMapping mapping =
        population::map_subpopulations(fid_, pid_, keep_, id, subpopu_buf);
    subpopu = mapping.labels_;
    subpopu_name = mapping.names_;
}

void GenotypeData::keep_indi(std::string indi_list_file) {
    std::vector<std::string> indi_list;
    read_indi_list(indi_list_file, indi_list);
    update_id_map_kp(indi_list, id_map_, keep_);
    LOGGER << keep_.size() << " individuals are kept from [" + indi_list_file + "]." << std::endl;
}

void GenotypeData::remove_indi(std::string indi_list_file) {
    std::vector<std::string> indi_list;
    read_indi_list(indi_list_file, indi_list);
    int prev_size = keep_.size();
    update_id_map_rm(indi_list, id_map_, keep_);
    LOGGER << prev_size - keep_.size() << " individuals are removed from [" + indi_list_file + "] and there are " << keep_.size() << " individuals remaining." << std::endl;
}

void GenotypeData::update_sex(std::string sex_file) {
    std::ifstream isex(sex_file.c_str());
    if (!isex) LOGGER.e(0, "cannot open the file [" + sex_file + "] to read.");
    LOGGER << "Reading sex information from [" + sex_file + "]." << std::endl;
    int icount = annotation_file::read_sex_codes(isex, id_map_, keep_, indi_num_, sex_, sex_file);
    isex.close();
    LOGGER << "Sex information for " << icount << " individuals are update from [" + sex_file + "]." << std::endl;
}

void GenotypeData::update_ref_a(std::string ref_a_file) {
    std::ifstream i_ref_a(ref_a_file.c_str());
    if (!i_ref_a) LOGGER.e(0, "cannot open the file [" + ref_a_file + "] to read.");
    LOGGER << "Reading reference alleles of SNPs from [" + ref_a_file + "]." << std::endl;
    int icount = annotation_file::read_ref_alleles(i_ref_a, snp_name_map_, allele1_, allele2_, ref_a_, other_a_);
    i_ref_a.close();
    LOGGER << "Reference alleles of " << icount << " SNPs are updated from [" + ref_a_file + "]." << std::endl;
    if (icount != snp_num_) LOGGER << "Warning: reference alleles of " << snp_num_ - icount << " SNPs have not been updated." << std::endl;
}

void GenotypeData::calcu_mu(bool ssq_flag) {
    LOGGER << "Calculating allele frequencies ..." << std::endl;
    population::MuInput input{
        keep_, include_, sex_, chr_, autosome_num_, dosage_flag_,
        snp_1_, snp_2_, geno_dose_, allele2_, ref_a_, snp_num_};
    population::MuResult result = population::calculate_mu(input);
    mu_ = std::move(result.mu_);

    if (result.missing_sex_on_x_) {
        LOGGER.w(0, "gender information (the 5th column of the .fam file) is required for analysis on chromosome X. GCTA assumes that those missing samples are females.");
    }
}

void GenotypeData::update_imp_rsq(std::string zinfofile) {
    std::ifstream i_rsq(zinfofile.c_str());
    if (!i_rsq) LOGGER.e(0, "cannot open the file [" + zinfofile + "] to read.");

    LOGGER << "Reading imputation Rsq of the SNPs from [" + zinfofile + "]." << std::endl;
    dosage_map::RsqUpdate update = dosage_map::read_rsq(i_rsq, snp_name_map_, snp_num_);
    imp_rsq_ = std::move(update.values_);
    i_rsq.close();

    LOGGER << "Imputation Rsq of " << update.updated_ << " SNPs are updated from [" + zinfofile + "]." << std::endl;
    if (update.updated_ != snp_num_) LOGGER << "Warning: imputation Rsq of " << snp_num_ - update.updated_ << " SNPs have not been updated." << std::endl;
}

void GenotypeData::update_freq(std::string freq) {
    std::ifstream ifreq(freq.c_str());
    if (!ifreq) LOGGER.e(0, "cannot open the file [" + freq + "] to read.");
    LOGGER << "Reading allele frequencies of the SNPs from [" + freq + "]." << std::endl;
    int icount = annotation_file::read_frequencies(ifreq, snp_name_map_, allele1_, allele2_, ref_a_, mu_, snp_num_);
    ifreq.close();

    LOGGER << "Allele frequencies of " << icount << " SNPs are updated from [" + freq + "]." << std::endl;
    if (icount != snp_num_) LOGGER << "Warning: allele frequencies of " << snp_num_ - icount << " SNPs have not been updated." << std::endl;
}

void GenotypeData::save_freq(bool ssq_flag) {
    if (mu_.empty()) calcu_mu(ssq_flag);
    genotype_text_writer::Input input{include_, keep_, snp_1_, snp_2_, geno_dose_, fid_, pid_,
                                      snp_name_, allele1_, ref_a_, mu_, dosage_flag_};
    genotype_text_writer::write_frequencies(input, out_);
}

void GenotypeData::read_indi_blup(std::string blup_indi_file) {
    std::ifstream i_indi_blup(blup_indi_file.c_str());
    if (!i_indi_blup) LOGGER.e(0, "cannot open the file [" + blup_indi_file + "] to read.");
    const snp_blup::GeneticValues genetic_values =
        snp_blup::read_genetic_values(i_indi_blup);
    i_indi_blup.close();

    update_id_map_kp(genetic_values.ids_, id_map_, keep_);
    const reml_sample_layout::SampleMap sample_map =
        reml_sample_layout::make_sample_map(fid_, pid_, keep_);
    varcmp_py_.setZero(keep_.size(), genetic_values.column_count_ / 2);
    snp_blup::align_genetic_values(varcmp_py_, genetic_values.ids_,
                                   genetic_values.rows_, sample_map.id_rows_, genetic_values.column_count_);
    LOGGER << "BLUP solution to the total genetic effects for " << keep_.size() << " individuals have been read from [" + blup_indi_file + "]." << std::endl;
}

bool GenotypeData::make_x_mat(Eigen::MatrixXf& genotypes) {
    if (mu_.empty()) calcu_mu();

    LOGGER << "Recoding genotypes (individual major mode) ..." << std::endl;
    genotype_matrix::Input input{include_, keep_, snp_1_, snp_2_, geno_dose_, allele1_, ref_a_, mu_, sex_, dosage_flag_};
    return genotype_matrix::make(input, genotypes);
}

bool GenotypeData::make_x_mat_d(Eigen::MatrixXf& genotypes) {
    if (mu_.empty()) calcu_mu();

    LOGGER << "Recoding genotypes for dominance effects (individual major mode) ..." << std::endl;
    genotype_matrix::Input input{include_, keep_, snp_1_, snp_2_, geno_dose_, allele1_, ref_a_, mu_, sex_, dosage_flag_};
    return genotype_matrix::make_dominance(input, genotypes);
}

void GenotypeData::std_x_mat(Eigen::MatrixXf& genotypes, EigenVector& sd_snp, bool grm_xchr_flag, bool miss_with_mu, bool divid_by_std) {
    if (mu_.empty()) calcu_mu();
    genotype_matrix::Input input{include_, keep_, snp_1_, snp_2_, geno_dose_, allele1_, ref_a_, mu_, sex_, dosage_flag_};
    genotype_matrix::standardize(input, genotypes, sd_snp, miss_with_mu, divid_by_std);
    if (!grm_xchr_flag) return;

    // for the X-chromosome
    check_sex();
    genotype_matrix::scale_xchr(input, genotypes, miss_with_mu);
}

void GenotypeData::std_x_mat_d(Eigen::MatrixXf& genotypes, EigenVector& sd_snp, bool miss_with_mu, bool divid_by_std) {
    if (mu_.empty()) calcu_mu();
    genotype_matrix::Input input{include_, keep_, snp_1_, snp_2_, geno_dose_, allele1_, ref_a_, mu_, sex_, dosage_flag_};
    genotype_matrix::standardize_dominance(input, genotypes, sd_snp, miss_with_mu, divid_by_std);
}

void GenotypeData::std_x_mat_subpopu(std::string subpopu_file, Eigen::MatrixXf& genotypes, EigenVector& sd_snp, bool grm_xchr_flag, bool miss_with_mu, bool divid_by_std) {
    std::vector<std::string> subpopu, subpopu_name;
    read_subpopu(subpopu_file, subpopu, subpopu_name);

    EigenMatrix subpopu_matrix = reml_design::coefficient_matrix<EigenMatrix::Scalar>(
        subpopu, "too many subpopulations specified in the file [" + subpopu_file + "].",
        "at least two sub-populations are required.");

    if (mu_.empty()) calcu_mu();

    population::standardize_subpopulations<EigenVector::Scalar>(
        genotypes, sd_snp, subpopu_matrix, include_, mu_, dosage_flag_, divid_by_std, miss_with_mu);

    if (!grm_xchr_flag) return;

    // for the X-chromosome
    check_sex();
    population::scale_chromosome_x(genotypes, sex_, keep_, miss_with_mu);
}

void GenotypeData::makex_eigen_vector(int j, EigenVector& snp_genotypes, bool resize, bool minus_2p) {
    genotype_vector::Input input{include_, keep_, snp_1_, snp_2_, allele1_, ref_a_, mu_};
    genotype_vector::make(input, j, resize, minus_2p, snp_genotypes);
}

// change here: returns standardized genotypes
void GenotypeData::makex_eigen_vector_std(int j, EigenVector& snp_genotypes, bool resize, double snp_std) {
    genotype_vector::Input input{include_, keep_, snp_1_, snp_2_, allele1_, ref_a_, mu_};
    genotype_vector::make_standardized(input, j, resize, snp_std, snp_genotypes);
}

void GenotypeData::save_x_mat(bool miss_with_mu, bool std) {
    if (std && dosage_flag_) LOGGER.e(0, "the data recode --method std action is invalid for dosage data.");
    if ((miss_with_mu || std) && mu_.empty()) calcu_mu();
    genotype_text_writer::Input input{include_, keep_, snp_1_, snp_2_, geno_dose_, fid_, pid_,
                                      snp_name_, allele1_, ref_a_, mu_, dosage_flag_};
    genotype_text_writer::write_x_mat(miss_with_mu, std, input, out_);
}

bool GenotypeData::make_x_mat_subset(Eigen::MatrixXf& genotypes, std::vector<int>& snp_indx, bool divid_by_std) {
    if (snp_indx.empty()) return false;
    if (mu_.empty()) calcu_mu();
    genotype_matrix::Input input{include_, keep_, snp_1_, snp_2_, geno_dose_, allele1_, ref_a_, mu_, sex_, dosage_flag_};
    return genotype_matrix::make_subset(input, snp_indx, divid_by_std, genotypes);
}

bool GenotypeData::make_x_mat_d_subset(Eigen::MatrixXf& genotypes, std::vector<int>& snp_indx, bool divid_by_std) {
    if (snp_indx.empty()) return false;
    if (mu_.empty()) calcu_mu();
    genotype_matrix::Input input{include_, keep_, snp_1_, snp_2_, geno_dose_, allele1_, ref_a_, mu_, sex_, dosage_flag_};
    return genotype_matrix::make_dominance_subset(input, snp_indx, divid_by_std, genotypes);
}
