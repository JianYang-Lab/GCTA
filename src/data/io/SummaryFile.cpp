#include "data/io/SummaryFile.h"

#include "infra/CommFunc.h"
#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <istream>
#include <iterator>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

template <typename Scalar>
void assignSummaryValue(const std::string& token, Scalar& destination, bool& missing) {
    if (token != "." && token != "NA" && token != "NAN") {
        destination = static_cast<Scalar>(atof(token.c_str()));
    } else {
        destination = static_cast<Scalar>(std::nan(""));
        missing = true;
    }
}

} // namespace

void SummaryFile::initMetaSnpMap(const std::vector<std::string>& snpList,
                                 std::map<std::string, int>& snpNameMap,
                                 std::vector<std::string>& snpName,
                                 std::vector<int>& remainSnp) {
    snpNameMap.clear();
    remainSnp.resize(snpList.size());
    for (std::size_t i = 0; i < snpList.size(); i++) {
        const std::size_t previousSize = snpNameMap.size();
        snpNameMap.insert(std::pair<std::string, int>(snpList[i], static_cast<int>(i)));
        if (snpNameMap.size() == previousSize) {
            LOGGER.e(0, "Duplicated SNP ID found: " + snpList[i] + ".");
        }
        remainSnp[i] = static_cast<int>(i);
    }
    snpName = snpList;
}

void SummaryFile::updateMetaSnp(std::map<std::string, int>& snpNameMap,
                                std::vector<std::string>& snpName,
                                std::vector<int>& snpRemain) {
    const std::vector<std::string> oldNames = snpName;
    const std::vector<int> oldRemain = snpRemain;
    const std::size_t snpCount = oldRemain.size();

    snpName.clear();
    snpName.resize(snpCount);
    snpRemain.clear();
    snpRemain.resize(snpCount);
    for (std::size_t i = 0; i < snpCount; i++) {
        snpName[i] = oldNames[oldRemain[i]];
        snpRemain[i] = static_cast<int>(i);
    }

    snpNameMap.clear();
    for (std::size_t i = 0; i < snpCount; i++) {
        snpNameMap.insert(std::pair<std::string, int>(snpName[i], static_cast<int>(i)));
    }
}

void SummaryFile::updateMtcojoSnpRm(const std::vector<std::string>& adjustedSnps,
                                    std::map<std::string, int>& snpIdMap,
                                    std::vector<int>& remainSnpIndx) {
    for (const std::string& snp : adjustedSnps) {
        snpIdMap.erase(snp);
    }

    remainSnpIndx.clear();
    remainSnpIndx.resize(snpIdMap.size());
    std::size_t i = 0;
    for (const auto& entry : snpIdMap) {
        remainSnpIndx[i++] = entry.second;
    }
    std::stable_sort(remainSnpIndx.begin(), remainSnpIndx.end());
}

std::vector<std::string> SummaryFile::readSnpListTxt(std::istream& input,
                                                     const std::string& filename,
                                                     std::map<std::string, int>& snpNameMap,
                                                     double threshold) {
    std::string line;
    std::vector<std::string> snpList;
    int lineNumber = 0;

    while (std::getline(input, line)) {
        lineNumber++;
        std::istringstream lineStream(line);
        std::istream_iterator<std::string> begin(lineStream), end;
        std::vector<std::string> fields(begin, end);
        if (fields.size() != 8) {
            LOGGER.e(0, "the GWAS summary data file [" + filename + "] should be in GCTA-COJO format, line " + std::to_string(lineNumber) + ".");
        }
        if (lineNumber == 1) continue;
        snpList.push_back(fields[0]);
        std::string value = fields[6];
        double pValue = 1.0;
        if (value != "." && value != "NA" && value != "NAN") pValue = atof(value.c_str());
        if (pValue < threshold && snpNameMap.find(fields[0]) == snpNameMap.end()) {
            int size = snpNameMap.size();
            snpNameMap.insert(std::pair<std::string, int>(fields[0], size));
        }
    }
    return snpList;
}

std::vector<std::string> SummaryFile::readSnpListGz(std::istream& input,
                                                    const std::string& filename,
                                                    std::map<std::string, int>& snpNameMap,
                                                    double threshold) {
    std::string token, value;
    std::vector<std::string> snpList;
    int lineNumber = 0;
    const int MAX_LINE_LENGTH = 1024;
    char line_buffer[MAX_LINE_LENGTH];

    const std::string errorMessage = "Failed to read [" + filename + "]. An error occurs in line ";

    while (1) {
        input.getline(line_buffer, MAX_LINE_LENGTH, '\n');
        if (input.fail() || !input.good()) break;
        lineNumber++;
        if (lineNumber == 1) continue;
        std::stringstream row(line_buffer);
        if (!(row >> token)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + line_buffer);
        snpList.push_back(token);
        for (int i = 0; i < 6; i++)
            if (!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + line_buffer);
        double pValue = 1.0;
        if (value != "." && value != "NA" && value != "NAN") pValue = atof(value.c_str());
        if (pValue < threshold && snpNameMap.find(token) == snpNameMap.end()) {
            int size = snpNameMap.size();
            snpNameMap.insert(std::pair<std::string, int>(token, size));
        }
    }
    return snpList;
}

template <typename Scalar>
std::vector<std::string> SummaryFile::removeFreqDiffSnps(
    const std::vector<std::string>& metaSnpName,
    const std::vector<int>& metaSnpRemain,
    const std::map<std::string, int>& snpNameMap,
    const std::vector<double>& refFreq,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& metaFreq,
    const std::vector<std::vector<bool>>& snpFlag,
    int ntrait, double freqThresh, const std::string& outfileName) {
    std::vector<std::string> afSnps;

    for (std::size_t i = 0; i < metaSnpRemain.size(); i++) {
        const int snpIndex = metaSnpRemain[i];
        const std::string& snpName = metaSnpName[snpIndex];
        std::vector<double> snpFreq;

        const auto refIter = snpNameMap.find(snpName);
        if (refIter != snpNameMap.end()) {
            snpFreq.push_back(refFreq[refIter->second] / 2.0);
        }

        for (int j = 0; j < ntrait; j++) {
            if (!snpFlag[j][snpIndex]) continue;
            const Scalar value = metaFreq(snpIndex, j);
            if (std::isnan(value)) continue;
            snpFreq.push_back(value);
        }

        double maxFreqDev = 0.0;
        for (std::size_t t1 = 0; t1 + 1 < snpFreq.size(); t1++) {
            for (std::size_t t2 = t1 + 1; t2 < snpFreq.size(); t2++) {
                const double freqDev = std::fabs(snpFreq[t1] - snpFreq[t2]);
                if (maxFreqDev < freqDev) maxFreqDev = freqDev;
            }
        }
        if (maxFreqDev > freqThresh) afSnps.push_back(snpName);
    }

    if (!afSnps.empty()) {
        const std::string afSnpFile = outfileName + ".freq.badsnps";
        std::ofstream output(afSnpFile.c_str());
        if (!output) LOGGER.e(0, "cannot open file [" + afSnpFile + "] to write bad SNPs.");
        for (const std::string& snp : afSnps) output << snp << std::endl;
        output.close();
        LOGGER.i(0, std::to_string(afSnps.size()) +
                        " SNP(s) have large difference of allele frequency between the GWAS summary data and the reference sample. These SNPs have been saved in [" +
                        afSnpFile + "].");
        if (afSnps.size() > metaSnpRemain.size() * 0.05) {
            LOGGER.e(0, "there are too many SNPs that have large difference in allele frequency. Please check the GWAS summary data.");
        }
    }

    return afSnps;
}

template <typename Scalar>
std::vector<std::string> SummaryFile::removeBadSnps(
    const std::vector<std::string>& snpName,
    const std::vector<int>& snpRemain,
    const std::vector<std::vector<bool>>& snpFlag,
    std::vector<std::vector<std::string>>& snpA1,
    std::vector<std::vector<std::string>>& snpA2,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snpFreq,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snpB,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snpSe,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snpPval,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snpN,
    const std::map<std::string, int>& plinkSnpNameMap,
    const std::vector<std::string>& snpRefA1,
    const std::vector<std::string>& snpRefA2,
    int ntarget, int ncovar, const std::string& outfileName) {
    const double minSe = 1e-6;
    const int nsnp = snpRemain.size();
    const int npheno = ntarget + ncovar;
    double snpFreqBak = 0.0;
    std::string snpA1Bak = "", snpA2Bak = "";
    std::vector<std::string> badSnps;

    for (int i = 0; i < nsnp; i++) {
        bool iterFlag = true;
        int snpIndx = -9;
        std::vector<std::string> alleleBuf;
        const auto iter = plinkSnpNameMap.find(snpName[snpRemain[i]]);
        if (iter != plinkSnpNameMap.end()) snpIndx = iter->second;
        if (snpIndx > 0) {
            alleleBuf.push_back(snpRefA1[snpIndx]);
            alleleBuf.push_back(snpRefA2[snpIndx]);
        } else {
            for (int j = 0; j < npheno; j++) {
                if (snpFlag[j][snpRemain[i]]) {
                    alleleBuf.push_back(snpA1[j][snpRemain[i]]);
                    alleleBuf.push_back(snpA2[j][snpRemain[i]]);
                    break;
                }
            }
        }

        snpA1Bak = alleleBuf[0];
        snpA2Bak = alleleBuf[1];
        for (int j = 0; j < npheno; j++) {
            if (!snpFlag[j][snpRemain[i]]) continue;
            alleleBuf.push_back(snpA1[j][snpRemain[i]]);
            alleleBuf.push_back(snpA2[j][snpRemain[i]]);
            if (std::isnan(snpB(snpRemain[i], j)) || std::isnan(snpSe(snpRemain[i], j)) ||
                std::isnan(snpPval(snpRemain[i], j)) || std::isnan(snpN(snpRemain[i], j))) {
                iterFlag = false;
                break;
            }
            if (snpSe(snpRemain[i], j) < minSe) {
                iterFlag = false;
                break;
            }
            if (iterFlag && (alleleBuf[0] != snpA1[j][snpRemain[i]])) {
                snpB(snpRemain[i], j) = -1 * snpB(snpRemain[i], j);
                if (!std::isnan(snpFreq(snpRemain[i], j)))
                    snpFreq(snpRemain[i], j) = 1 - snpFreq(snpRemain[i], j);
                std::swap(snpA1[j][snpRemain[i]], snpA2[j][snpRemain[i]]);
            }
            snpFreqBak = snpFreq(snpRemain[i], j);
        }

        std::stable_sort(alleleBuf.begin(), alleleBuf.end());
        alleleBuf.erase(std::unique(alleleBuf.begin(), alleleBuf.end()), alleleBuf.end());
        if (alleleBuf.size() != 2) iterFlag = false;
        if (!iterFlag) badSnps.push_back(snpName[snpRemain[i]]);

        if (!snpFlag[0][snpRemain[i]]) {
            snpA1[0][snpRemain[i]] = snpA1Bak;
            snpA2[0][snpRemain[i]] = snpA2Bak;
            snpFreq(snpRemain[i], 0) = snpFreqBak;
        }
    }

    if (!badSnps.empty()) {
        const std::string badSnpFile = outfileName + ".badsnps";
        std::ofstream output(badSnpFile.c_str());
        if (!output) LOGGER.e(0, "cannot open file [" + badSnpFile + "] to write bad SNPs.");
        for (const std::string& snp : badSnps) output << snp << std::endl;
        output.close();
        LOGGER.i(0, std::to_string(badSnps.size()) +
                        " SNPs have missing value or mismatched alleles. These SNPs have been saved in [" +
                        badSnpFile + "].");
    }

    std::stable_sort(badSnps.begin(), badSnps.end());
    return badSnps;
}

template <typename Scalar>
double SummaryFile::readSingleTraitTxt(std::istream& input, const std::string& filename,
                                       const std::map<std::string, int>& idMap,
                                       std::vector<std::string>& snpA1, std::vector<std::string>& snpA2,
                                       Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snpFreq,
                                       Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snpB,
                                       Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snpSe,
                                       Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snpPval,
                                       Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snpN,
                                       std::vector<bool>& snpFlag) {
    std::string line;
    std::vector<double> variances;
    int lineNumber = 0;

    while (std::getline(input, line)) {
        lineNumber++;
        std::istringstream lineStream(line);
        std::istream_iterator<std::string> begin(lineStream), end;
        std::vector<std::string> fields(begin, end);
        if (fields.size() != 8) {
            LOGGER.e(0, "the GWAS summary data file [" + filename + "] should be in GCTA-COJO format, line " + std::to_string(lineNumber) + ".");
        }
        if (lineNumber == 1) continue;
        const auto iter = idMap.find(fields[0]);
        if (iter == idMap.end()) continue;

        const int index = iter->second;
        snpA1[index] = fields[1];
        snpA2[index] = fields[2];
        uppercase_legacy(snpA1[index]);
        uppercase_legacy(snpA2[index]);

        bool missing = false;
        assignSummaryValue(fields[3], snpFreq(index), missing);
        assignSummaryValue(fields[4], snpB(index), missing);
        assignSummaryValue(fields[5], snpSe(index), missing);
        assignSummaryValue(fields[6], snpPval(index), missing);
        assignSummaryValue(fields[7], snpN(index), missing);
        snpFlag[index] = true;

        if (!missing) {
            const Scalar hValue = 2 * snpFreq(index) * (1 - snpFreq(index));
            const double heterozygosity = static_cast<double>(hValue);
            const double beta = static_cast<double>(snpB(index));
            const double se = static_cast<double>(snpSe(index));
            const double sample_size = static_cast<double>(snpN(index));
            variances.push_back(heterozygosity * beta * beta + heterozygosity * sample_size * se * se);
        }
    }

    return variances.empty() ? 0.0 : CommFunc::median(variances);
}

template <typename Scalar>
double SummaryFile::readSingleTraitGz(std::istream& input, const std::string& filename,
                                      const std::map<std::string, int>& idMap,
                                      std::vector<std::string>& snpA1, std::vector<std::string>& snpA2,
                                      Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snpFreq,
                                      Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snpB,
                                      Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snpSe,
                                      Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snpPval,
                                      Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snpN,
                                      std::vector<bool>& snpFlag) {
    const int MAX_LINE_LENGTH = 1024;
    char line_buffer[MAX_LINE_LENGTH];
    std::vector<double> variances;
    int lineNumber = 0;

    const std::string errorMessage = "Failed to read [" + filename + "]. An error occurs in line ";

    while (1) {
        input.getline(line_buffer, MAX_LINE_LENGTH, '\n');
        if (input.fail() || !input.good()) break;
        lineNumber++;
        if (lineNumber == 1) continue;

        std::istringstream row(line_buffer);
        std::string snpName, a1, a2;
        if (!(row >> snpName)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + line_buffer);
        const auto iter = idMap.find(snpName);
        if (iter == idMap.end()) continue;

        const int index = iter->second;
        if (!(row >> a1)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + line_buffer);
        uppercase_legacy(a1);
        snpA1[index] = a1;
        if (!(row >> a2)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + line_buffer);
        uppercase_legacy(a2);
        snpA2[index] = a2;

        bool missing = false;
        std::string value;
        if (!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + line_buffer);
        assignSummaryValue(value, snpFreq(index), missing);
        if (!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + line_buffer);
        assignSummaryValue(value, snpB(index), missing);
        if (!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + line_buffer);
        assignSummaryValue(value, snpSe(index), missing);
        if (!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + line_buffer);
        assignSummaryValue(value, snpPval(index), missing);
        if (!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + line_buffer);
        assignSummaryValue(value, snpN(index), missing);
        snpFlag[index] = true;

        if (!missing) {
            const Scalar hValue = 2 * snpFreq(index) * (1 - snpFreq(index));
            const double heterozygosity = static_cast<double>(hValue);
            const double beta = static_cast<double>(snpB(index));
            const double se = static_cast<double>(snpSe(index));
            const double sample_size = static_cast<double>(snpN(index));
            variances.push_back(heterozygosity * beta * beta + heterozygosity * sample_size * se * se);
        }
    }

    return variances.empty() ? 0.0 : CommFunc::median(variances);
}

template std::vector<std::string> SummaryFile::removeFreqDiffSnps<double>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::map<std::string, int>&, const std::vector<double>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::vector<std::vector<bool>>&, int, double, const std::string&);
template std::vector<std::string> SummaryFile::removeFreqDiffSnps<float>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::map<std::string, int>&, const std::vector<double>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::vector<std::vector<bool>>&, int, double, const std::string&);
template std::vector<std::string> SummaryFile::removeBadSnps<double>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::vector<std::vector<bool>>&, std::vector<std::vector<std::string>>&,
    std::vector<std::vector<std::string>>&,
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::map<std::string, int>&, const std::vector<std::string>&,
    const std::vector<std::string>&, int, int, const std::string&);
template std::vector<std::string> SummaryFile::removeBadSnps<float>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::vector<std::vector<bool>>&, std::vector<std::vector<std::string>>&,
    std::vector<std::vector<std::string>>&,
    Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::map<std::string, int>&, const std::vector<std::string>&,
    const std::vector<std::string>&, int, int, const std::string&);

template double SummaryFile::readSingleTraitTxt<double>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, std::vector<bool>&);
template double SummaryFile::readSingleTraitTxt<float>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, std::vector<bool>&);
template double SummaryFile::readSingleTraitGz<double>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, std::vector<bool>&);
template double SummaryFile::readSingleTraitGz<float>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, std::vector<bool>&);
