#include "data/io/AnnotationFile.h"

#include "infra/Logger.h"

#include <cstdlib>

namespace AnnotationFile {
    int readSexCodes(std::istream &input, const std::map<std::string, int> &idMap,
                     const std::vector<int> &keep, int individualCount,
                     std::vector<int> &sex, const std::string &filename) {
        int icount = 0;
        std::string str_buf, fid, pid;
        sex.clear();
        sex.resize(individualCount);
        std::vector<int> confirm(individualCount);
        while (input) {
            input >> fid;
            if (input.eof()) break;
            input >> pid;
            input >> str_buf;
            if (str_buf != "1" && str_buf != "2" && str_buf != "M" && str_buf != "F") {
                LOGGER.e(0, "unrecognized sex code: \"" + fid + " " + pid + " " + str_buf + "\" in [" + filename + "].");
            }
            const auto iter = idMap.find(fid + ":" + pid);
            if (iter != idMap.end()) {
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

    int readRefAlleles(std::istream &input, const std::map<std::string, int> &snpNameMap,
                       const std::vector<std::string> &allele1,
                       const std::vector<std::string> &allele2,
                       std::vector<std::string> &refA,
                       std::vector<std::string> &otherA) {
        int icount = 0;
        std::string str_buf, ref_A_buf;
        while (input) {
            input >> str_buf;
            if (input.eof()) break;
            const auto iter = snpNameMap.find(str_buf);
            input >> ref_A_buf;
            if (iter != snpNameMap.end()) {
                if (ref_A_buf == allele1[iter->second]) {
                    refA[iter->second] = allele1[iter->second];
                    otherA[iter->second] = allele2[iter->second];
                } else if (ref_A_buf == allele2[iter->second]) {
                    refA[iter->second] = allele2[iter->second];
                    otherA[iter->second] = allele1[iter->second];
                } else {
                    LOGGER.e(0, "invalid reference allele for SNP \"" + str_buf + "\".");
                }
                icount++;
            }
            std::getline(input, str_buf);
        }
        return icount;
    }

    int readFrequencies(std::istream &input, const std::map<std::string, int> &snpNameMap,
                        const std::vector<std::string> &allele1,
                        const std::vector<std::string> &allele2,
                        const std::vector<std::string> &refA,
                        std::vector<double> &mu, int snpCount) {
        std::string ref_A_buf;
        double fbuf = 0.0;
        std::string snp_name_buf, str_buf;
        int icount = 0;
        mu.clear();
        mu.resize(snpCount, 0.0);
        while (input) {
            input >> snp_name_buf;
            if (input.eof()) break;
            const auto iter = snpNameMap.find(snp_name_buf);
            input >> ref_A_buf;
            input >> str_buf;
            fbuf = std::atof(str_buf.c_str());
            if (iter != snpNameMap.end()) {
                if (fbuf > 1.0 || fbuf < 0.0) {
                    LOGGER.e(0, "invalid value of allele frequency for the SNP " + snp_name_buf + ".");
                }
                if (ref_A_buf != allele1[iter->second] && ref_A_buf != allele2[iter->second]) {
                    LOGGER.e(0, "Invalid allele type \"" + ref_A_buf + "\" for the SNP " + snp_name_buf + ".");
                }
                if (ref_A_buf == refA[iter->second]) mu[iter->second] = fbuf * 2.0;
                else mu[iter->second] = (1.0 - fbuf) * 2.0;
                icount++;
            }
            std::getline(input, str_buf);
        }
        return icount;
    }
}
