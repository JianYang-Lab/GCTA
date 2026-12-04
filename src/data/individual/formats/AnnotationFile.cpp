#include "data/individual/formats/AnnotationFile.h"

#include "infra/Logger.h"

#include <cstdlib>
#include <istream>
#include <map>
#include <string>
#include <vector>

namespace annotation_file {
int read_sex_codes(std::istream& input, const std::map<std::string, int>& id_map,
                   const std::vector<int>& keep, int individual_count,
                   std::vector<int>& sex, const std::string& filename) {
    int icount = 0;
    std::string str_buf, fid, pid;
    sex.clear();
    sex.resize(individual_count);
    std::vector<int> confirm(individual_count);
    while (input) {
        input >> fid;
        if (input.eof()) break;
        input >> pid;
        input >> str_buf;
        if (str_buf != "1" && str_buf != "2" && str_buf != "M" && str_buf != "F") {
            LOGGER.e(0, "unrecognized sex code: \"" + fid + " " + pid + " " + str_buf + "\" in [" + filename + "].");
        }
        const auto iter = id_map.find(fid + ":" + pid);
        if (iter != id_map.end()) {
            if (str_buf == "M" || str_buf == "1") sex[iter->second] = 1;
            else if (str_buf == "F" || str_buf == "2") sex[iter->second] = 2;
            confirm[iter->second] = 1;
            icount++;
        }
        std::getline(input, str_buf);
    }

    for (const int sample : keep) {
        if (confirm[sample] != 1) {
            LOGGER.e(0, "the sex information for all of the included individuals should be updated.");
        }
    }
    return icount;
}

int read_ref_alleles(std::istream& input, const std::map<std::string, int>& snp_name_map,
                     const std::vector<std::string>& allele1,
                     const std::vector<std::string>& allele2,
                     std::vector<std::string>& ref_a,
                     std::vector<std::string>& other_a) {
    int icount = 0;
    std::string str_buf, ref_a_buf;
    while (input) {
        input >> str_buf;
        if (input.eof()) break;
        const auto iter = snp_name_map.find(str_buf);
        input >> ref_a_buf;
        if (iter != snp_name_map.end()) {
            if (ref_a_buf == allele1[iter->second]) {
                ref_a[iter->second] = allele1[iter->second];
                other_a[iter->second] = allele2[iter->second];
            } else if (ref_a_buf == allele2[iter->second]) {
                ref_a[iter->second] = allele2[iter->second];
                other_a[iter->second] = allele1[iter->second];
            } else {
                LOGGER.e(0, "invalid reference allele for SNP \"" + str_buf + "\".");
            }
            icount++;
        }
        std::getline(input, str_buf);
    }
    return icount;
}

int read_frequencies(std::istream& input, const std::map<std::string, int>& snp_name_map,
                     const std::vector<std::string>& allele1,
                     const std::vector<std::string>& allele2,
                     const std::vector<std::string>& ref_a,
                     std::vector<double>& mu, int snp_count) {
    std::string ref_a_buf;
    double allele_freq = 0.0;
    std::string snp_name_buf, str_buf;
    int icount = 0;
    mu.clear();
    mu.resize(snp_count, 0.0);
    while (input) {
        input >> snp_name_buf;
        if (input.eof()) break;
        const auto iter = snp_name_map.find(snp_name_buf);
        input >> ref_a_buf;
        input >> str_buf;
        allele_freq = std::atof(str_buf.c_str());
        if (iter != snp_name_map.end()) {
            if (allele_freq > 1.0 || allele_freq < 0.0) {
                LOGGER.e(0, "invalid value of allele frequency for the SNP " + snp_name_buf + ".");
            }
            if (ref_a_buf != allele1[iter->second] && ref_a_buf != allele2[iter->second]) {
                LOGGER.e(0, "Invalid allele type \"" + ref_a_buf + "\" for the SNP " + snp_name_buf + ".");
            }
            if (ref_a_buf == ref_a[iter->second]) mu[iter->second] = allele_freq * 2.0;
            else mu[iter->second] = (1.0 - allele_freq) * 2.0;
            icount++;
        }
        std::getline(input, str_buf);
    }
    return icount;
}
} // namespace annotation_file
