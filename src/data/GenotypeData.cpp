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

#include "data/GenotypeData.h"

#include "analysis/Population.h"
#include "analysis/REMLDesign.h"
#include "analysis/REMLInput.h"
#include "analysis/REMLSampleLayout.h"
#include "analysis/SNPBLUP.h"

#include "data/GenotypeMatrix.h"
#include "data/GenotypeVector.h"
#include "data/MultiFileMerge.h"
#include "data/SnpFilter.h"
#include "data/SnpSet.h"
#include "data/io/AnnotationFile.h"
#include "data/io/BedFile.h"
#include "data/io/BimFile.h"
#include "data/io/DosageMap.h"
#include "data/io/FamFile.h"
#include "data/io/GenotypeTextWriter.h"
#include "data/io/IdList.h"
#include "data/io/PlinkWriter.h"

#include "infra/Logger.h"
#include "infra/io/zfstream.h"
#include "infra/utils.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <ios>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

GenotypeData::GenotypeData(int autosomeNum, double rmLdCutoff, std::string outputPrefix) {
    _autosome_num = autosomeNum;
    _rm_ld_cutoff = rmLdCutoff;
    _out = std::move(outputPrefix);
    _dosage_flag = false;
    _grm_bin_flag = false;
    _within_family = false;
    _grm_mkl = NULL;
    _geno_mkl = NULL;
}

void GenotypeData::check_autosome() {
    for (int i = 0; i < _include.size(); i++) {
        if (_chr[_include[i]] > _autosome_num) LOGGER.e(0, "this option is for the autosomal SNPs only. Please check the option --autosome.");
    }
}

void GenotypeData::check_chrX() {
    for (int i = 0; i < _include.size(); i++) {
        if (_chr[_include[i]] != (_autosome_num + 1)) LOGGER.e(0, "this option is for SNPs on the X chromosome only.");
    }
}

void GenotypeData::check_sex() {
    for (int i = 0; i < _keep.size(); i++) {
        if (_sex[_keep[i]] != 1 && _sex[_keep[i]] != 2) LOGGER.e(0, "sex information of the individual \"" + _fid[_keep[i]] + " " + _pid[_keep[i]] + "\" is missing.\nUse --update-sex option to update the sex information of the individuals.");
    }
}

void GenotypeData::read_famfile(std::string famfile) {
    std::ifstream Fam(famfile.c_str());
    if (!Fam) LOGGER.e(0, "cannot open the file [" + famfile + "] to read.");
    LOGGER << "Reading PLINK FAM file from [" + famfile + "]." << std::endl;

    FamFile::Records records = FamFile::readTokenFam(Fam);
    _fid = std::move(records.familyIds);
    _pid = std::move(records.individualIds);
    _fa_id = std::move(records.fatherIds);
    _mo_id = std::move(records.motherIds);
    _sex = std::move(records.sexes);
    _pheno = std::move(records.phenotypes);
    Fam.clear();
    Fam.close();
    _indi_num = _fid.size();
    LOGGER << _indi_num << " individuals to be included from [" + famfile + "]." << std::endl;

    // Initialize _keep
    init_keep();
}

void GenotypeData::init_keep() {
    _keep.clear();
    _keep.resize(_indi_num);
    _id_map.clear();
    int i = 0, size = 0;
    for (i = 0; i < _indi_num; i++) {
        _keep[i] = i;
        _id_map.insert(std::pair<std::string, int>(_fid[i] + ":" + _pid[i], i));
        if (size == _id_map.size()) LOGGER.e(0, "Duplicate individual ID found: \"" + _fid[i] + "\t" + _pid[i] + "\".");
        size = _id_map.size();
    }
}

void GenotypeData::read_bimfile(std::string bimfile) {
    // Read bim file: recombination rate is defined between SNP i and SNP i-1
    std::ifstream Bim(bimfile.c_str());
    if (!Bim) LOGGER.e(0, "cannot open the file [" + bimfile + "] to read.");
    LOGGER << "Reading PLINK BIM file from [" + bimfile + "]." << std::endl;
    BimFile::Records records = BimFile::readTokenBim(Bim);
    _chr = std::move(records.chromosomes);
    _snp_name = std::move(records.snpNames);
    _genet_dst = std::move(records.geneticDistances);
    _bp = std::move(records.positions);
    _allele1 = std::move(records.allele1);
    _allele2 = std::move(records.allele2);
    Bim.close();
    _snp_num = _chr.size();
    _ref_A = _allele1;
    _other_A = _allele2;
    LOGGER << _snp_num << " SNPs to be included from [" + bimfile + "]." << std::endl;

    // Initialize _include
    init_include();
}

void GenotypeData::init_include() {
    _include.clear();
    _include.resize(_snp_num);
    _snp_name_map.clear();
    int i = 0, size = 0;
    for (i = 0; i < _snp_num; i++) {
        _include[i] = i;
        if (_snp_name_map.find(_snp_name[i]) != _snp_name_map.end()) {
            LOGGER << "Warning: Duplicated SNP ID \"" + _snp_name[i] + "\" ";
            std::stringstream ss;
            ss << _snp_name[i] << "_" << i + 1;
            _snp_name[i] = ss.str();
            LOGGER << "has been changed to \"" + _snp_name[i] + "\"\n.";
        }
        _snp_name_map.insert(std::pair<std::string, int>(_snp_name[i], i));
    }
}

// some code are adopted from PLINK with modifications
void GenotypeData::read_bedfile(std::string bedfile) {
    int i = 0;

    // Flag for reading individuals and SNPs
    std::vector<int> rindi, rsnp;
    get_rindi(rindi);
    get_rsnp(rsnp);

    if (_include.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    if (_keep.size() == 0) LOGGER.e(0, "no individual is retained for analysis.");

    // Read bed file
    std::fstream BIT(bedfile.c_str(), std::ios::in | std::ios::binary);
    if (!BIT) LOGGER.e(0, "cannot open the file [" + bedfile + "] to read.");
    LOGGER << "Reading PLINK BED file from [" + bedfile + "] in SNP-major format ..." << std::endl;
    char ch;
    for (i = 0; i < 3; i++) BIT.read(&ch, 1); // skip the first three bytes
    BedFile::Planes planes;
    if (!BedFile::readSnpMajor(BIT, _snp_num, _indi_num, rsnp, rindi, _include.size(), _keep.size(), planes))
        LOGGER.e(0, "problem with the BED file ... has the FAM/BIM file been changed?");
    _snp_1 = std::move(planes.first);
    _snp_2 = std::move(planes.second);
    BIT.clear();
    BIT.close();
    LOGGER << "Genotype data for " << _keep.size() << " individuals and " << _include.size() << " SNPs to be included from [" + bedfile + "]." << std::endl;

    update_fam(rindi);
    update_bim(rsnp);
}

void GenotypeData::get_rsnp(std::vector<int>& rsnp) {
    rsnp = membership_mask(_snp_name, _snp_name_map);
}

void GenotypeData::get_rindi(std::vector<int>& rindi) {
    rindi.clear();
    rindi.resize(_indi_num);
    for (int i = 0; i < _indi_num; i++) {
        if (_id_map.find(_fid[i] + ":" + _pid[i]) != _id_map.end()) rindi[i] = 1;
        else rindi[i] = 0;
    }
}

void GenotypeData::update_bim(std::vector<int>& rsnp) {
    int i = 0;

    // update bim information
    std::vector<int> chr_buf, bp_buf;
    std::vector<std::string> a1_buf, a2_buf, ref_A_buf, other_A_buf;
    std::vector<std::string> snp_name_buf;
    std::vector<double> genet_dst_buf, impRsq_buf;
    for (i = 0; i < _snp_num; i++) {
        if (!rsnp[i]) continue;
        chr_buf.push_back(_chr[i]);
        snp_name_buf.push_back(_snp_name[i]);
        genet_dst_buf.push_back(_genet_dst[i]);
        bp_buf.push_back(_bp[i]);
        a1_buf.push_back(_allele1[i]);
        a2_buf.push_back(_allele2[i]);
        ref_A_buf.push_back(_ref_A[i]);
        other_A_buf.push_back(_other_A[i]);
        if (_impRsq.size() > 0) impRsq_buf.push_back(_impRsq[i]);
    }
    _chr.clear();
    _snp_name.clear();
    _genet_dst.clear();
    _bp.clear();
    _allele1.clear();
    _allele2.clear();
    _ref_A.clear();
    _other_A.clear();
    _impRsq.clear();
    _chr = chr_buf;
    _snp_name = snp_name_buf;
    _genet_dst = genet_dst_buf;
    _bp = bp_buf;
    _allele1 = a1_buf;
    _allele2 = a2_buf;
    _ref_A = ref_A_buf;
    _other_A = other_A_buf;
    _impRsq = impRsq_buf;
    _snp_num = _chr.size();
    _include.clear();
    _include.resize(_snp_num);
    _snp_name_map.clear();

    for (i = 0; i < _snp_num; i++) {
        _include[i] = i;
        _snp_name_map.insert(std::pair<std::string, int>(_snp_name[i], i));
    }
}

void GenotypeData::update_fam(std::vector<int>& rindi) {
    // update fam information
    int i = 0;
    std::vector<std::string> fid_buf, pid_buf, fa_id_buf, mo_id_buf;
    std::vector<int> sex_buf;
    std::vector<double> pheno_buf;
    for (i = 0; i < _indi_num; i++) {
        if (!rindi[i]) continue;
        fid_buf.push_back(_fid[i]);
        pid_buf.push_back(_pid[i]);
        fa_id_buf.push_back(_fa_id[i]);
        mo_id_buf.push_back(_mo_id[i]);
        sex_buf.push_back(_sex[i]);
        pheno_buf.push_back(_pheno[i]);
    }
    _fid.clear();
    _pid.clear();
    _fa_id.clear();
    _mo_id.clear();
    _sex.clear();
    _pheno.clear();
    _fid = fid_buf;
    _pid = pid_buf;
    _fa_id = fa_id_buf;
    _mo_id = mo_id_buf;
    _sex = sex_buf;
    _pheno = pheno_buf;

    _indi_num = _fid.size();
    _keep.clear();
    _keep.resize(_indi_num);
    _id_map.clear();
    for (i = 0; i < _indi_num; i++) {
        _keep[i] = i;
        _id_map.insert(std::pair<std::string, int>(_fid[i] + ":" + _pid[i], i));
    }
}

// Read the multiple bfiles
std::vector<std::string> GenotypeData::read_bfile_list(std::string bfile_list) {
    std::ifstream bin_list(bfile_list.c_str());
    if (!bin_list)
        LOGGER.e(0, "cannot open the file [" + bfile_list + "] to read.");
    std::vector<std::string> multi_bfiles = IdList::readFilePrefixes(bin_list);
    bin_list.close();

    LOGGER.i(0, "There are " + std::to_string(multi_bfiles.size()) + " PLINK genotype files specified in [" + bfile_list + "].");
    return (multi_bfiles);
}

void read_single_famfile(std::string famfile, std::vector<std::string>& fid, std::vector<std::string>& pid, std::vector<std::string>& fa_id, std::vector<std::string>& mo_id, std::vector<int>& sex, std::vector<double>& pheno, bool msg_flag) {
    std::ifstream Fam(famfile.c_str());
    if (!Fam) LOGGER.e(0, "cannot open the file [" + famfile + "] to read.");
    if (msg_flag) LOGGER.i(0, "Reading PLINK FAM file from [" + famfile + "].");

    FamFile::Records records = FamFile::readTokenFam(Fam);
    fid = std::move(records.familyIds);
    pid = std::move(records.individualIds);
    fa_id = std::move(records.fatherIds);
    mo_id = std::move(records.motherIds);
    sex = std::move(records.sexes);
    pheno = std::move(records.phenotypes);
    Fam.clear();
    Fam.close();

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

    _fid.clear();
    _pid.clear();
    _fa_id.clear();
    _mo_id.clear();
    _sex.clear();
    _pheno.clear();
    for (i = 0; i < nbfiles; i++) {
        famfile = multi_bfiles[i] + ".fam";
        // Read the fam file
        read_single_famfile(famfile, tfid, tpid, tfa_id, tmo_id, tsex, tpheno, false);
        // Individual ID
        update_keep(tfid, tpid, tfa_id, tmo_id, tsex, tpheno, famfile);
    }

    // Sample size
    _indi_num = _fid.size();

    LOGGER.i(0, std::to_string(_indi_num) + " individuals have been included from the PLINK FAM files.");
}

void GenotypeData::update_keep(std::vector<std::string> fid_buf, std::vector<std::string> pid_buf, std::vector<std::string> fa_id_buf, std::vector<std::string> mo_id_buf, std::vector<int> sex_buf, std::vector<double> pheno_buf, std::string famfile) {
    MultiFileMerge::FamRecords records{fid_buf, pid_buf, fa_id_buf, mo_id_buf, sex_buf, pheno_buf};
    MultiFileMerge::FamRecords merged{_fid, _pid, _fa_id, _mo_id, _sex, _pheno};
    MultiFileMerge::updateKeep(records, famfile, merged, _id_map, _keep);
    _fid = std::move(merged.fid);
    _pid = std::move(merged.pid);
    _fa_id = std::move(merged.faId);
    _mo_id = std::move(merged.moId);
    _sex = std::move(merged.sex);
    _pheno = std::move(merged.pheno);
}

void GenotypeData::update_include(std::vector<int> chr_buf, std::vector<std::string> snpid_buf, std::vector<double> gd_buf, std::vector<int> bp_buf, std::vector<std::string> a1_buf, std::vector<std::string> a2_buf, int file_indx) {
    MultiFileMerge::BimRecords records{chr_buf, snpid_buf, gd_buf, bp_buf, a1_buf, a2_buf};
    MultiFileMerge::BimRecords merged{_chr, _snp_name, _genet_dst, _bp, _allele1, _allele2};
    MultiFileMerge::updateInclude(records, file_indx, _snp_name_per_chr, merged);
    _chr = std::move(merged.chr);
    _snp_name = std::move(merged.snpId);
    _genet_dst = std::move(merged.genetDst);
    _bp = std::move(merged.bp);
    _allele1 = std::move(merged.allele1);
    _allele2 = std::move(merged.allele2);
    snpid_buf = std::move(records.snpId);
}

void read_single_bimfile(std::string bimfile, std::vector<int>& chr, std::vector<std::string>& snp_name, std::vector<double>& genet_dst, std::vector<int>& bp, std::vector<std::string>& allele1, std::vector<std::string>& allele2, bool msg_flag) {
    // Read bim file: recombination rate is defined between SNP i and SNP i-1
    int ibuf = 0;
    std::string cbuf = "0";
    double dbuf = 0.0;
    std::string str_buf;
    std::ifstream Bim(bimfile.c_str());
    if (!Bim) LOGGER.e(0, "cannot open the file [" + bimfile + "] to read.");
    if (msg_flag) LOGGER.i(0, "Reading PLINK BIM file from [" + bimfile + "].");

    chr.clear();
    snp_name.clear();
    genet_dst.clear();
    bp.clear();
    allele1.clear();
    allele2.clear();
    while (Bim) {
        Bim >> ibuf;
        if (Bim.eof()) break;
        chr.push_back(ibuf);
        Bim >> str_buf;
        snp_name.push_back(str_buf);
        Bim >> dbuf;
        genet_dst.push_back(dbuf);
        Bim >> ibuf;
        bp.push_back(ibuf);
        Bim >> cbuf;
        uppercase_legacy(cbuf);
        allele1.push_back(cbuf);
        Bim >> cbuf;
        uppercase_legacy(cbuf);
        allele2.push_back(cbuf);
    }
    Bim.close();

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

    _snp_name_per_chr.clear();
    for (i = 0; i < nbfiles; i++) {
        bimfile = multi_bfiles[i] + ".bim";
        read_single_bimfile(bimfile, tchr, tsnp_name, tgenet_dst, tbp, tallele1, tallele2, false);
        update_include(tchr, tsnp_name, tgenet_dst, tbp, tallele1, tallele2, i);
    }

    // Initialize the variables
    _snp_num = _snp_name.size();
    _include.clear();
    _include.resize(_snp_num);
    for (i = 0; i < _snp_num; i++) {
        _snp_name_map.insert(std::pair<std::string, int>(_snp_name[i], i));
        _include[i] = i;
    }
    _ref_A = _allele1;
    _other_A = _allele2;

    LOGGER.i(0, std::to_string(_snp_num) + " SNPs to be included from PLINK BIM files.");
}

// Read multiple .bed files
void update_id_chr_map(std::map<std::string, std::string>& chr_map, std::map<std::string, int> id_map) {
    MultiFileMerge::pruneChrMap(chr_map, id_map);
}

void retrieve_snp(std::map<std::string, std::string> snp_chr_map, std::map<std::string, int> snp_id_map, std::vector<std::vector<std::pair<int, int>>>& rsnp, int nbfiles) {
    MultiFileMerge::retrieveSnp(snp_chr_map, snp_id_map, rsnp, nbfiles);
}

void read_single_bedfile(std::string bedfile, std::vector<std::pair<int, int>> rsnp, std::vector<int> rindi, std::vector<std::vector<bool>>& snp1, std::vector<std::vector<bool>>& snp2, bool msg_flag) {
    int nsnp_chr = rsnp.size(), nindi_chr = rindi.size();

    // Read bed file
    std::fstream BIT(bedfile.c_str(), std::ios::in | std::ios::binary);
    if (!BIT) LOGGER.e(0, "cannot open the file [" + bedfile + "] to read.");
    if (msg_flag) LOGGER.i(0, "Reading PLINK BED file from [" + bedfile + "] in SNP-major format ...");

    // skip the first three bytes
    char ch;
    for (int i = 0; i < 3; i++) BIT.read(&ch, 1);
    if (!BedFile::readSnpMajorIndexed(BIT, rsnp, rindi, snp1, snp2))
        LOGGER.e(0, "problem with the BED file ... has the FAM/BIM file been changed?");
    BIT.clear();
    BIT.close();

    if (msg_flag) LOGGER.i(0, "Genotype data for " + std::to_string(nindi_chr) + " individuals and " + std::to_string(nsnp_chr) + " SNPs to be included from [" + bedfile + "].");
}

void GenotypeData::read_multi_bedfiles(std::vector<std::string> multi_bfiles) {
    int i = 0, nbfiles = multi_bfiles.size();
    std::string bedfile = "";
    std::vector<std::vector<std::pair<int, int>>> rsnp;
    std::vector<int> rindi_flag, rsnp_flag;

    if (_include.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    if (_keep.size() == 0) LOGGER.e(0, "no individual is retained for analysis.");

    LOGGER.i(0, "Reading PLINK BED files ...");
    // Initialize the matrix
    _snp_1.clear();
    _snp_2.clear();
    _snp_1.resize(_include.size());
    _snp_2.resize(_include.size());
    for (i = 0; i < _include.size(); i++) {
        _snp_1[i].resize(_keep.size());
        _snp_2[i].resize(_keep.size());
    }

    // Update the map to retrieve individuals and SNPs
    update_id_chr_map(_snp_name_per_chr, _snp_name_map);

    // Reset variables
    get_rindi(rindi_flag);
    get_rsnp(rsnp_flag);
    update_fam(rindi_flag);
    update_bim(rsnp_flag);

    retrieve_snp(_snp_name_per_chr, _snp_name_map, rsnp, nbfiles);

    // Read the coded genotypes
    for (i = 0; i < nbfiles; i++) {
        if (rsnp[i].size() == 0) {
            LOGGER.i(0, "Skip reading " + multi_bfiles[i] + ".bed, no SNPs retained on this chromosome.");
            continue;
        }
        bedfile = multi_bfiles[i] + ".bed";
        read_single_bedfile(bedfile, rsnp[i], rindi_flag, _snp_1, _snp_2, false);
    }

    LOGGER.i(0, "Genotype data for " + std::to_string(_keep.size()) + " individuals and " + std::to_string(_include.size()) + " SNPs have been included.");
}

void GenotypeData::read_imp_info_mach_gz(std::string zinfofile) {
    _dosage_flag = true;

    gzifstream zinf;
    zinf.open(zinfofile.c_str());
    if (!zinf.is_open()) LOGGER.e(0, "cannot open the file [" + zinfofile + "] to read.");

    LOGGER << "Reading map file of the imputed dosage data from [" + zinfofile + "]." << std::endl;
    DosageMap::Mach map = DosageMap::readMachGz(zinf, zinfofile);
    _snp_name = std::move(map.snpNames);
    _allele1 = std::move(map.firstAlleles);
    _allele2 = std::move(map.secondAlleles);
    _impRsq = std::move(map.rsq);
    zinf.clear();
    zinf.close();
    _snp_num = _snp_name.size();
    _chr.resize(_snp_num);
    _bp.resize(_snp_num);
    _genet_dst.resize(_snp_num);
    _ref_A = _allele1;
    _other_A = _allele2;

    // Initialize _include
    init_include();
    LOGGER << _snp_num << " SNPs to be included from [" + zinfofile + "]." << std::endl;
}

void GenotypeData::read_imp_info_mach(std::string infofile) {
    _dosage_flag = true;
    if (infofile.substr(infofile.length() - 3, 3) == ".gz") LOGGER.e(0, "the --dosage-mach option doesn't support .gz file any more. Please check the --dosage-mach-gz option.");

    std::ifstream inf(infofile.c_str());
    if (!inf.is_open()) LOGGER.e(0, "cannot open the file [" + infofile + "] to read.");

    LOGGER << "Reading map file of the imputed dosage data from [" + infofile + "]." << std::endl;
    DosageMap::Mach map = DosageMap::readMach(inf, infofile);
    _snp_name = std::move(map.snpNames);
    _allele1 = std::move(map.firstAlleles);
    _allele2 = std::move(map.secondAlleles);
    _impRsq = std::move(map.rsq);
    inf.close();
    _snp_num = _snp_name.size();
    _chr.resize(_snp_num);
    _bp.resize(_snp_num);
    _genet_dst.resize(_snp_num);
    _ref_A = _allele1;
    _other_A = _allele2;

    // Initialize _include
    init_include();
    LOGGER << _snp_num << " SNPs to be included from [" + infofile + "]." << std::endl;
}

void GenotypeData::read_imp_dose_mach_gz(std::string zdosefile, std::string kp_indi_file, std::string rm_indi_file, std::string blup_indi_file) {
    if (_include.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");

    int i = 0;
    std::vector<int> rsnp;
    get_rsnp(rsnp);

    gzifstream zinf;
    zinf.open(zdosefile.c_str());
    if (!zinf.is_open()) LOGGER.e(0, "cannot open the file [" + zdosefile + "] to read.");

    const DosageMap::MachFilter filter = DosageMap::readMachFilter(kp_indi_file, rm_indi_file, blup_indi_file);
    const bool blup_indi_flag = filter.blupEnabled;

    LOGGER << "Reading dosage data from [" + zdosefile + "] in individual-major format (Note: may use huge RAM)." << std::endl;
    DosageMap::MachIndividuals individuals = DosageMap::readMachIndividuals(zinf, filter);
    _fid = std::move(individuals.familyIds);
    _pid = std::move(individuals.individualIds);
    std::vector<std::string> kept_id = std::move(individuals.ids);
    std::vector<int> kp_it = std::move(individuals.selected);
    _geno_dose.clear();
    zinf.clear();
    zinf.close();
    LOGGER << "(Imputed dosage data for " << kp_it.size() << " individuals detected)." << std::endl;
    _indi_num = _fid.size();

    zinf.open(zdosefile.c_str());
    _geno_dose = DosageMap::readMachDosage(zinf, _snp_num, rsnp, _include.size(), kp_it).values;
    zinf.clear();
    zinf.close();

    LOGGER << "Imputed dosage data for " << kept_id.size() << " individuals are included from [" << zdosefile << "]." << std::endl;
    _fa_id.resize(_indi_num);
    _mo_id.resize(_indi_num);
    _sex.resize(_indi_num);
    _pheno.resize(_indi_num);
    for (i = 0; i < _indi_num; i++) {
        _fa_id[i] = _mo_id[i] = "0";
        _sex[i] = -9;
        _pheno[i] = -9;
    }

    // initialize keep
    init_keep();
    update_id_map_kp(kept_id, _id_map, _keep);
    if (_keep.size() == 0) LOGGER.e(0, "no individual is retained for analysis.");

    if (blup_indi_flag) read_indi_blup(blup_indi_file);

    // update data
    update_bim(rsnp);
}

void GenotypeData::read_imp_dose_mach(std::string dosefile, std::string kp_indi_file, std::string rm_indi_file, std::string blup_indi_file) {
    if (_include.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    if (dosefile.substr(dosefile.length() - 3, 3) == ".gz") LOGGER.e(0, "the --dosage-mach option doesn't support .gz file any more. Please check the --dosage-mach-gz option.");

    int i = 0;
    std::vector<int> rsnp;
    get_rsnp(rsnp);

    std::ifstream idose(dosefile.c_str());
    if (!idose) LOGGER.e(0, "cannot open the file [" + dosefile + "] to read.");

    const DosageMap::MachFilter filter = DosageMap::readMachFilter(kp_indi_file, rm_indi_file, blup_indi_file);
    const bool blup_indi_flag = filter.blupEnabled;

    LOGGER << "Reading dosage data from [" + dosefile + "] in individual-major format (Note: may use huge RAM)." << std::endl;
    DosageMap::MachIndividuals individuals = DosageMap::readMachIndividuals(idose, filter);
    _fid = std::move(individuals.familyIds);
    _pid = std::move(individuals.individualIds);
    std::vector<std::string> kept_id = std::move(individuals.ids);
    std::vector<int> kp_it = std::move(individuals.selected);
    _geno_dose.clear();
    idose.close();
    LOGGER << "(Imputed dosage data for " << kp_it.size() << " individuals detected)." << std::endl;
    _indi_num = _fid.size();

    idose.open(dosefile.c_str());
    _geno_dose = DosageMap::readMachDosage(idose, _snp_num, rsnp, _include.size(), kp_it).values;
    idose.close();

    LOGGER << "Imputed dosage data for " << kept_id.size() << " individuals are included from [" << dosefile << "]." << std::endl;
    _fa_id.resize(_indi_num);
    _mo_id.resize(_indi_num);
    _sex.resize(_indi_num);
    _pheno.resize(_indi_num);
    for (i = 0; i < _indi_num; i++) {
        _fa_id[i] = _mo_id[i] = "0";
        _sex[i] = -9;
        _pheno[i] = -9;
    }

    // initialize keep
    init_keep();
    update_id_map_kp(kept_id, _id_map, _keep);
    if (_keep.size() == 0) LOGGER.e(0, "no individual is retained for analysis.");

    if (blup_indi_flag) read_indi_blup(blup_indi_file);

    // update data
    update_bim(rsnp);
}

void GenotypeData::read_imp_info_beagle(std::string zinfofile) {
    _dosage_flag = true;

    gzifstream zinf;
    zinf.open(zinfofile.c_str());
    if (!zinf.is_open()) LOGGER.e(0, "cannot open the file [" + zinfofile + "] to read.");
    LOGGER << "Reading summary information of the imputed SNPs (BEAGLE output) ..." << std::endl;
    DosageMap::Beagle map = DosageMap::readBeagle(zinf, zinfofile);
    _chr = std::move(map.chromosomes);
    _snp_name = std::move(map.snpNames);
    _bp = std::move(map.positions);
    _allele1 = std::move(map.firstAlleles);
    _allele2 = std::move(map.secondAlleles);
    _impRsq = std::move(map.rsq);
    zinf.clear();
    zinf.close();
    _snp_num = _snp_name.size();
    LOGGER << _snp_num << " SNPs to be included from [" + zinfofile + "]." << std::endl;
    _genet_dst.resize(_snp_num);
    _ref_A = _allele1;
    _other_A = _allele2;

    // Initialize _include
    init_include();
}

void GenotypeData::read_imp_dose_beagle(std::string zdosefile, std::string kp_indi_file, std::string rm_indi_file, std::string blup_indi_file) {
    if (_include.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    std::vector<int> rsnp;
    get_rsnp(rsnp);

    gzifstream zinf;
    zinf.open(zdosefile.c_str());
    if (!zinf.is_open()) LOGGER.e(0, "cannot open the file [" + zdosefile + "] to read.");
    LOGGER << "Reading imputed dosage scores (BEAGLE output) ..." << std::endl;
    _fid = DosageMap::readBeagleSamples(zinf);
    _pid = _fid;
    _indi_num = _fid.size();
    _fa_id.resize(_indi_num);
    _mo_id.resize(_indi_num);
    _sex.resize(_indi_num);
    _pheno.resize(_indi_num);
    LOGGER << _indi_num << " individuals to be included from [" + zdosefile + "]." << std::endl;
    init_keep();
    if (!kp_indi_file.empty()) keep_indi(kp_indi_file);
    if (!blup_indi_file.empty()) read_indi_blup(blup_indi_file);
    if (!rm_indi_file.empty()) remove_indi(rm_indi_file);

    std::vector<int> rindi;
    get_rindi(rindi);
    _geno_dose = DosageMap::readBeagleDosage(zinf, _snp_name, rsnp, rindi, _include.size(), _keep.size());
    zinf.clear();
    zinf.close();
}

void GenotypeData::save_plink() {
    if (_dosage_flag) dose2bed();

    std::vector<PlinkWriter::Sample> samples(_keep.size());
    for (int i = 0; i < _keep.size(); i++) {
        const int sample = _keep[i];
        samples[i] = {_fid[sample], _pid[sample], _fa_id[sample], _mo_id[sample], _sex[sample], _pheno[sample]};
    }
    std::vector<PlinkWriter::Marker> markers(_include.size());
    for (int i = 0; i < _include.size(); i++) {
        const int marker = _include[i];
        markers[i] = {_chr[marker], _snp_name[marker], _genet_dst[marker], _bp[marker], _allele1[marker], _allele2[marker]};
    }
    PlinkWriter::Input input{samples, markers, _snp_1, _snp_2, _include, _keep};
    PlinkWriter::write(input, _out);
}

void GenotypeData::dose2bed() {
    PlinkWriter::DosageInput input{_geno_dose, _include, _keep, _snp_num, _indi_num, _snp_1, _snp_2};
    PlinkWriter::toHardCall(input);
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
    snplist = SnpSet::readNameList(i_snplist);
    i_snplist.close();
}

void GenotypeData::read_snp_sets(std::string snpset_file, std::vector<std::string>& set_name, std::vector<std::vector<std::string>>& snpset) {
    std::ifstream in_snpset(snpset_file.c_str());
    if (!in_snpset) LOGGER.e(0, "cannot open the file [" + snpset_file + "] to read.");
    LOGGER << "\nReading SNP sets from [" + snpset_file + "]." << std::endl;
    const SnpSet::ParseResult result = SnpSet::parse(in_snpset, _snp_name_map);
    set_name = result.setNames;
    snpset = result.snpSets;
    std::vector<std::string> snp_name = result.snpNames;
    in_snpset.close();
    update_id_map_kp(snp_name, _snp_name_map, _include);
    LOGGER << snp_name.size() << " SNPs in " << snpset.size() << " sets have been included." << std::endl;
}

void GenotypeData::read_LD_target_SNPs(std::string snplistfile) {
    // Read snplist file
    _ld_target_snp.clear();
    read_snplist(snplistfile, _ld_target_snp);

    int i = 0, prev_target_snp_num = _ld_target_snp.size();
    std::map<std::string, int> snp_map_buf;
    for (i = 0; i < _snp_num; i++) snp_map_buf.insert(std::pair<std::string, int>(_snp_name[i], i));
    _ld_target_snp = SnpFilter::filterTargetList(snp_map_buf, _snp_name_map, _ld_target_snp);
    _include.clear();
    for (std::map<std::string, int>::iterator iter = _snp_name_map.begin(); iter != _snp_name_map.end(); iter++) _include.push_back(iter->second);
    std::stable_sort(_include.begin(), _include.end());
    if (_ld_target_snp.size() == 0) LOGGER.e(0, "no target SNP is retained to estimate the LD structure.");
    else LOGGER << prev_target_snp_num << " target SNPs are read from [" + snplistfile + "], " << _ld_target_snp.size() << " of which exist in the data." << std::endl;
}

void GenotypeData::extract_snp(std::string snplistfile) {
    std::vector<std::string> snplist;
    read_snplist(snplistfile, snplist);
    update_id_map_kp(snplist, _snp_name_map, _include);
    LOGGER << _include.size() << " SNPs are extracted from [" + snplistfile + "]." << std::endl;
}

void GenotypeData::extract_single_snp(std::string snpname) {
    std::vector<std::string> snplist;
    snplist.push_back(snpname);
    update_id_map_kp(snplist, _snp_name_map, _include);
    if (_include.empty()) LOGGER.e(0, "cannot find the SNP [" + snpname + "] in the data.");
    else LOGGER << "Only the SNP [" + snpname + "] is included in the analysis." << std::endl;
}

void GenotypeData::extract_region_snp(std::string snpname, int wind_size) {
    LOGGER << "Extracting SNPs " << wind_size / 1000 << "kb away from the SNP [" << snpname << "] in either direction ..." << std::endl;
    std::map<std::string, int>::iterator iter = _snp_name_map.find(snpname);
    if (iter == _snp_name_map.end()) LOGGER.e(0, "cannot find the SNP [" + snpname + "] in the data.");
    std::vector<std::string> snplist = SnpFilter::namesInRegion(_include, _chr, _bp, _snp_name, _chr[iter->second], _bp[iter->second], wind_size);
    if (snplist.empty()) LOGGER.e(0, "no SNP found in this region.");
    update_id_map_kp(snplist, _snp_name_map, _include);
    LOGGER << _include.size() << " SNPs are extracted." << std::endl;
}

void GenotypeData::extract_region_bp(int chr, int bp, int wind_size) {
    LOGGER << "Extracting SNPs " << wind_size / 1000 << "kb away from the position [chr=" << chr << "; bp=" << bp << "] in either direction ..." << std::endl;
    std::vector<std::string> snplist = SnpFilter::namesInRegion(_include, _chr, _bp, _snp_name, chr, bp, wind_size);
    if (snplist.empty()) LOGGER.e(0, "no SNP found in this region.");
    update_id_map_kp(snplist, _snp_name_map, _include);
    LOGGER << _include.size() << " SNPs are extracted." << std::endl;
}

void GenotypeData::exclude_snp(std::string snplistfile) {
    std::vector<std::string> snplist;
    read_snplist(snplistfile, snplist);
    int prev_size = _include.size();
    update_id_map_rm(snplist, _snp_name_map, _include);
    LOGGER << prev_size - _include.size() << " SNPs are excluded from [" + snplistfile + "] and there are " << _include.size() << " SNPs remaining." << std::endl;
}

void GenotypeData::exclude_region_snp(std::string snpname, int wind_size) {
    LOGGER << "Excluding SNPs " << wind_size / 1000 << "kb away from the SNP [" << snpname << "] in either direction ..." << std::endl;
    std::map<std::string, int>::iterator iter = _snp_name_map.find(snpname);
    if (iter == _snp_name_map.end()) LOGGER.e(0, "cannot find the SNP [" + snpname + "] in the data.");
    std::vector<std::string> snplist = SnpFilter::namesInRegion(_include, _chr, _bp, _snp_name, _chr[iter->second], _bp[iter->second], wind_size);
    if (snplist.empty()) LOGGER.e(0, "no SNP found in this region.");
    update_id_map_rm(snplist, _snp_name_map, _include);
    LOGGER << _include.size() << " SNPs have been excluded." << std::endl;
}

void GenotypeData::exclude_region_bp(int chr, int bp, int wind_size) {
    LOGGER << "Excluding SNPs " << wind_size / 1000 << "kb away from the position [chr=" << chr << "; bp=" << bp << "] in either direction ..." << std::endl;
    std::vector<std::string> snplist = SnpFilter::namesInRegion(_include, _chr, _bp, _snp_name, chr, bp, wind_size);
    if (snplist.empty()) LOGGER.e(0, "no SNP found in this region.");
    update_id_map_rm(snplist, _snp_name_map, _include);
    LOGGER << _include.size() << " SNPs are excluded." << std::endl;
}

void GenotypeData::exclude_single_snp(std::string snpname) {
    std::vector<std::string> snplist;
    snplist.push_back(snpname);
    int include_size = _include.size();
    update_id_map_rm(snplist, _snp_name_map, _include);
    if (_include.size() == include_size) LOGGER.e(0, "cannot find the SNP [" + snpname + "] in the data.");
    else LOGGER << "The SNP [" + snpname + "] has been excluded from the analysis." << std::endl;
}

void GenotypeData::extract_chr(int chr_start, int chr_end) {
    SnpFilter::Result result = SnpFilter::filterChrRange(_snp_name_map, _chr, chr_start, chr_end);
    _snp_name_map = std::move(result.snpNameMap);
    _include = std::move(result.include);
    if (chr_start != chr_end) LOGGER << _include.size() << " SNPs from chromosome " << chr_start << " to chromosome " << chr_end << " are included in the analysis." << std::endl;
    else LOGGER << _include.size() << " SNPs on chromosome " << chr_start << " are included in the analysis." << std::endl;
}

void GenotypeData::filter_snp_maf(double maf) {
    if (_mu.empty()) calcu_mu();

    LOGGER << "Filtering SNPs with MAF > " << maf << " ..." << std::endl;
    int prev_size = _include.size();
    SnpFilter::Result result = SnpFilter::filterMafMin(_snp_name_map, _mu, maf);
    _snp_name_map = std::move(result.snpNameMap);
    _include = std::move(result.include);
    if (_include.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    else {
        LOGGER << "After filtering SNPs with MAF > " << maf << ", there are " << _include.size() << " SNPs (" << prev_size - _include.size() << " SNPs with MAF < " << maf << ")." << std::endl;
    }
}

void GenotypeData::filter_snp_max_maf(double max_maf) {
    if (_mu.empty()) calcu_mu();

    LOGGER << "Filtering SNPs with MAF < " << max_maf << " ..." << std::endl;
    int prev_size = _include.size();
    SnpFilter::Result result = SnpFilter::filterMafMax(_snp_name_map, _mu, max_maf);
    _snp_name_map = std::move(result.snpNameMap);
    _include = std::move(result.include);
    if (_include.size() == 0) LOGGER.e(0, "no SNP is retained for analysis.");
    else {
        LOGGER << "After filtering SNPs with MAF < " << max_maf << ", there are " << _include.size() << " SNPs (" << prev_size - _include.size() << " SNPs with MAF > " << max_maf << ")." << std::endl;
    }
}

void GenotypeData::filter_impRsq(double rsq_cutoff) {
    if (_impRsq.empty()) LOGGER << "Warning: the option --imput-rsq is inactive because GCTA can't find the imputation quality scores for the SNPs. Use the option --update-imput-rsq to input the imputation quality scores." << std::endl;
    LOGGER << "Filtering SNPs with imputation Rsq > " << rsq_cutoff << " ..." << std::endl;
    std::map<std::string, int> id_map_buf(_snp_name_map);
    int prev_size = _include.size();
    DosageMap::RsqFilter filter = DosageMap::filterRsq(id_map_buf, _impRsq, rsq_cutoff);
    _snp_name_map = std::move(filter.snpNameMap);
    _include = std::move(filter.include);
    LOGGER << "After filtering for imputation Rsq > " << rsq_cutoff << ", there are " << _include.size() << " SNPs (" << prev_size - _include.size() << " SNPs with imputation Rsq < " << rsq_cutoff << ")." << std::endl;
}

void GenotypeData::read_indi_list(std::string indi_list_file, std::vector<std::string>& indi_list) {
    std::ifstream i_indi_list(indi_list_file.c_str());
    if (!i_indi_list) LOGGER.e(0, "cannot open the file [" + indi_list_file + "] to read.");
    indi_list = IdList::readIndividualList(i_indi_list);
    i_indi_list.close();
}

int GenotypeData::read_fac(std::ifstream& ifstrm, std::vector<std::string>& ID, std::vector<std::vector<std::string>>& fac) {
    REMLInput::Rows rows;
    rows.ids = std::move(ID);
    rows.values = std::move(fac);
    const int fac_num = REMLInput::readFactor(ifstrm, rows);
    ID = std::move(rows.ids);
    fac = std::move(rows.values);
    return fac_num;
}

void GenotypeData::read_subpopu(std::string filename, std::vector<std::string>& subpopu, std::vector<std::string>& subpopu_name) {
    LOGGER << "Reading sub-population information from [" + filename + "]." << std::endl;
    std::ifstream ifstream_subpopu(filename.c_str());
    if (!ifstream_subpopu) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");

    std::vector<std::string> ID;
    std::vector<std::vector<std::string>> subpopu_buf;
    read_fac(ifstream_subpopu, ID, subpopu_buf);
    update_id_map_kp(ID, _id_map, _keep);
    LOGGER << "Sub-population information for " << _keep.size() << " individuals matched to the genotype data." << std::endl;

    Population::SubpopulationMapping mapping =
        Population::mapSubpopulations(_fid, _pid, _keep, ID, subpopu_buf);
    subpopu = mapping.labels;
    subpopu_name = mapping.names;
}

void GenotypeData::keep_indi(std::string indi_list_file) {
    std::vector<std::string> indi_list;
    read_indi_list(indi_list_file, indi_list);
    update_id_map_kp(indi_list, _id_map, _keep);
    LOGGER << _keep.size() << " individuals are kept from [" + indi_list_file + "]." << std::endl;
}

void GenotypeData::remove_indi(std::string indi_list_file) {
    std::vector<std::string> indi_list;
    read_indi_list(indi_list_file, indi_list);
    int prev_size = _keep.size();
    update_id_map_rm(indi_list, _id_map, _keep);
    LOGGER << prev_size - _keep.size() << " individuals are removed from [" + indi_list_file + "] and there are " << _keep.size() << " individuals remaining." << std::endl;
}

void GenotypeData::update_sex(std::string sex_file) {
    std::ifstream isex(sex_file.c_str());
    if (!isex) LOGGER.e(0, "cannot open the file [" + sex_file + "] to read.");
    LOGGER << "Reading sex information from [" + sex_file + "]." << std::endl;
    int icount = AnnotationFile::readSexCodes(isex, _id_map, _keep, _indi_num, _sex, sex_file);
    isex.close();
    LOGGER << "Sex information for " << icount << " individuals are update from [" + sex_file + "]." << std::endl;
}

void GenotypeData::update_ref_A(std::string ref_A_file) {
    std::ifstream i_ref_A(ref_A_file.c_str());
    if (!i_ref_A) LOGGER.e(0, "cannot open the file [" + ref_A_file + "] to read.");
    LOGGER << "Reading reference alleles of SNPs from [" + ref_A_file + "]." << std::endl;
    int icount = AnnotationFile::readRefAlleles(i_ref_A, _snp_name_map, _allele1, _allele2, _ref_A, _other_A);
    i_ref_A.close();
    LOGGER << "Reference alleles of " << icount << " SNPs are updated from [" + ref_A_file + "]." << std::endl;
    if (icount != _snp_num) LOGGER << "Warning: reference alleles of " << _snp_num - icount << " SNPs have not been updated." << std::endl;
}

void GenotypeData::calcu_mu(bool ssq_flag) {
    LOGGER << "Calculating allele frequencies ..." << std::endl;
    Population::MuInput input{
        _keep, _include, _sex, _chr, _autosome_num, _dosage_flag,
        _snp_1, _snp_2, _geno_dose, _allele2, _ref_A, _snp_num};
    Population::MuResult result = Population::calculateMu(input);
    _mu = std::move(result.mu);

    if (result.missingSexOnX) {
        LOGGER.w(0, "gender information (the 5th column of the .fam file) is required for analysis on chromosome X. GCTA assumes that those missing samples are females.");
    }
}

void GenotypeData::update_impRsq(std::string zinfofile) {
    std::ifstream iRsq(zinfofile.c_str());
    if (!iRsq) LOGGER.e(0, "cannot open the file [" + zinfofile + "] to read.");

    LOGGER << "Reading imputation Rsq of the SNPs from [" + zinfofile + "]." << std::endl;
    DosageMap::RsqUpdate update = DosageMap::readRsq(iRsq, _snp_name_map, _snp_num);
    _impRsq = std::move(update.values);
    iRsq.close();

    LOGGER << "Imputation Rsq of " << update.updated << " SNPs are updated from [" + zinfofile + "]." << std::endl;
    if (update.updated != _snp_num) LOGGER << "Warning: imputation Rsq of " << _snp_num - update.updated << " SNPs have not been updated." << std::endl;
}

void GenotypeData::update_freq(std::string freq) {
    std::ifstream ifreq(freq.c_str());
    if (!ifreq) LOGGER.e(0, "cannot open the file [" + freq + "] to read.");
    LOGGER << "Reading allele frequencies of the SNPs from [" + freq + "]." << std::endl;
    int icount = AnnotationFile::readFrequencies(ifreq, _snp_name_map, _allele1, _allele2, _ref_A, _mu, _snp_num);
    ifreq.close();

    LOGGER << "Allele frequencies of " << icount << " SNPs are updated from [" + freq + "]." << std::endl;
    if (icount != _snp_num) LOGGER << "Warning: allele frequencies of " << _snp_num - icount << " SNPs have not been updated." << std::endl;
}

void GenotypeData::save_freq(bool ssq_flag) {
    if (_mu.empty()) calcu_mu(ssq_flag);
    GenotypeTextWriter::Input input{_include, _keep, _snp_1, _snp_2, _geno_dose, _fid, _pid,
                                    _snp_name, _allele1, _ref_A, _mu, _dosage_flag};
    GenotypeTextWriter::writeFrequencies(input, _out);
}

void GenotypeData::read_indi_blup(std::string blup_indi_file) {
    std::ifstream i_indi_blup(blup_indi_file.c_str());
    if (!i_indi_blup) LOGGER.e(0, "cannot open the file [" + blup_indi_file + "] to read.");
    const SNPBLUP::GeneticValues genetic_values =
        SNPBLUP::readGeneticValues(i_indi_blup);
    i_indi_blup.close();

    update_id_map_kp(genetic_values.ids, _id_map, _keep);
    const REMLSampleLayout::SampleMap sample_map =
        REMLSampleLayout::makeSampleMap(_fid, _pid, _keep);
    _varcmp_Py.setZero(_keep.size(), genetic_values.columnCount / 2);
    SNPBLUP::alignGeneticValues(_varcmp_Py, genetic_values.ids,
                                genetic_values.rows, sample_map.idRows, genetic_values.columnCount);
    LOGGER << "BLUP solution to the total genetic effects for " << _keep.size() << " individuals have been read from [" + blup_indi_file + "]." << std::endl;
}

bool GenotypeData::make_XMat(Eigen::MatrixXf& X) {
    if (_mu.empty()) calcu_mu();

    LOGGER << "Recoding genotypes (individual major mode) ..." << std::endl;
    GenotypeMatrix::Input input{_include, _keep, _snp_1, _snp_2, _geno_dose, _allele1, _ref_A, _mu, _sex, _dosage_flag};
    return GenotypeMatrix::make(input, X);
}

bool GenotypeData::make_XMat_d(Eigen::MatrixXf& X) {
    if (_mu.empty()) calcu_mu();

    LOGGER << "Recoding genotypes for dominance effects (individual major mode) ..." << std::endl;
    GenotypeMatrix::Input input{_include, _keep, _snp_1, _snp_2, _geno_dose, _allele1, _ref_A, _mu, _sex, _dosage_flag};
    return GenotypeMatrix::makeDominance(input, X);
}

void GenotypeData::std_XMat(Eigen::MatrixXf& X, eigenVector& sd_SNP, bool grm_xchr_flag, bool miss_with_mu, bool divid_by_std) {
    if (_mu.empty()) calcu_mu();
    GenotypeMatrix::Input input{_include, _keep, _snp_1, _snp_2, _geno_dose, _allele1, _ref_A, _mu, _sex, _dosage_flag};
    GenotypeMatrix::standardize(input, X, sd_SNP, miss_with_mu, divid_by_std);
    if (!grm_xchr_flag) return;

    // for the X-chromosome
    check_sex();
    GenotypeMatrix::scaleXchr(input, X, miss_with_mu);
}

void GenotypeData::std_XMat_d(Eigen::MatrixXf& X, eigenVector& sd_SNP, bool miss_with_mu, bool divid_by_std) {
    if (_mu.empty()) calcu_mu();
    GenotypeMatrix::Input input{_include, _keep, _snp_1, _snp_2, _geno_dose, _allele1, _ref_A, _mu, _sex, _dosage_flag};
    GenotypeMatrix::standardizeDominance(input, X, sd_SNP, miss_with_mu, divid_by_std);
}

void GenotypeData::std_XMat_subpopu(std::string subpopu_file, Eigen::MatrixXf& X, eigenVector& sd_SNP, bool grm_xchr_flag, bool miss_with_mu, bool divid_by_std) {
    std::vector<std::string> subpopu, subpopu_name;
    read_subpopu(subpopu_file, subpopu, subpopu_name);

    eigenMatrix S = REMLDesign::coefficientMatrix<eigenMatrix::Scalar>(
        subpopu, "too many subpopulations specified in the file [" + subpopu_file + "].",
        "at least two sub-populations are required.");

    if (_mu.empty()) calcu_mu();

    Population::standardizeSubpopulations<eigenVector::Scalar>(
        X, sd_SNP, S, _include, _mu, _dosage_flag, divid_by_std, miss_with_mu);

    if (!grm_xchr_flag) return;

    // for the X-chromosome
    check_sex();
    Population::scaleChromosomeX(X, _sex, _keep, miss_with_mu);
}

void GenotypeData::makex_eigenVector(int j, eigenVector& x, bool resize, bool minus_2p) {
    GenotypeVector::Input input{_include, _keep, _snp_1, _snp_2, _allele1, _ref_A, _mu};
    GenotypeVector::make(input, j, resize, minus_2p, x);
}

// change here: returns standardized genotypes
void GenotypeData::makex_eigenVector_std(int j, eigenVector& x, bool resize, double snp_std) {
    GenotypeVector::Input input{_include, _keep, _snp_1, _snp_2, _allele1, _ref_A, _mu};
    GenotypeVector::makeStandardized(input, j, resize, snp_std, x);
}

void GenotypeData::save_XMat(bool miss_with_mu, bool std) {
    if (std && _dosage_flag) LOGGER.e(0, "the --recode-std is invalid for dosage data.");
    if ((miss_with_mu || std) && _mu.empty()) calcu_mu();
    GenotypeTextWriter::Input input{_include, _keep, _snp_1, _snp_2, _geno_dose, _fid, _pid,
                                    _snp_name, _allele1, _ref_A, _mu, _dosage_flag};
    GenotypeTextWriter::writeXMat(miss_with_mu, std, input, _out);
}

bool GenotypeData::make_XMat_subset(Eigen::MatrixXf& X, std::vector<int>& snp_indx, bool divid_by_std) {
    if (snp_indx.empty()) return false;
    if (_mu.empty()) calcu_mu();
    GenotypeMatrix::Input input{_include, _keep, _snp_1, _snp_2, _geno_dose, _allele1, _ref_A, _mu, _sex, _dosage_flag};
    return GenotypeMatrix::makeSubset(input, snp_indx, divid_by_std, X);
}

bool GenotypeData::make_XMat_d_subset(Eigen::MatrixXf& X, std::vector<int>& snp_indx, bool divid_by_std) {
    if (snp_indx.empty()) return false;
    if (_mu.empty()) calcu_mu();
    GenotypeMatrix::Input input{_include, _keep, _snp_1, _snp_2, _geno_dose, _allele1, _ref_A, _mu, _sex, _dosage_flag};
    return GenotypeMatrix::makeDominanceSubset(input, snp_indx, divid_by_std, X);
}
