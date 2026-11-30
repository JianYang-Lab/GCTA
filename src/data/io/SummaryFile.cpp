#include "data/io/SummaryFile.h"

#include "infra/CommFunc.h"
#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iterator>
#include <sstream>
#include <utility>

namespace {

template<typename Scalar>
void assignSummaryValue(const std::string &token, Scalar &destination, bool &missing) {
    if(token != "." && token != "NA" && token != "NAN") {
        destination = static_cast<Scalar>(atof(token.c_str()));
    } else {
        destination = static_cast<Scalar>(std::nan(""));
        missing = true;
    }
}

}

void SummaryFile::initMetaSnpMap(const std::vector<std::string> &snpList,
                                 std::map<std::string, int> &snpNameMap,
                                 std::vector<std::string> &snpName,
                                 std::vector<int> &remainSnp) {
    snpNameMap.clear();
    remainSnp.resize(snpList.size());
    for(std::size_t i = 0; i < snpList.size(); i++) {
        const std::size_t previousSize = snpNameMap.size();
        snpNameMap.insert(std::pair<std::string, int>(snpList[i], static_cast<int>(i)));
        if(snpNameMap.size() == previousSize) {
            LOGGER.e(0, "Duplicated SNP ID found: " + snpList[i] + ".");
        }
        remainSnp[i] = static_cast<int>(i);
    }
    snpName = snpList;
}

void SummaryFile::updateMetaSnp(std::map<std::string, int> &snpNameMap,
                                std::vector<std::string> &snpName,
                                std::vector<int> &snpRemain) {
    const std::vector<std::string> oldNames = snpName;
    const std::vector<int> oldRemain = snpRemain;
    const std::size_t snpCount = oldRemain.size();

    snpName.clear();
    snpName.resize(snpCount);
    snpRemain.clear();
    snpRemain.resize(snpCount);
    for(std::size_t i = 0; i < snpCount; i++) {
        snpName[i] = oldNames[oldRemain[i]];
        snpRemain[i] = static_cast<int>(i);
    }

    snpNameMap.clear();
    for(std::size_t i = 0; i < snpCount; i++) {
        snpNameMap.insert(std::pair<std::string, int>(snpName[i], static_cast<int>(i)));
    }
}

void SummaryFile::updateMtcojoSnpRm(const std::vector<std::string> &adjustedSnps,
                                    std::map<std::string, int> &snpIdMap,
                                    std::vector<int> &remainSnpIndx) {
    for(const std::string &snp : adjustedSnps) {
        snpIdMap.erase(snp);
    }

    remainSnpIndx.clear();
    remainSnpIndx.resize(snpIdMap.size());
    std::size_t i = 0;
    for(const auto &entry : snpIdMap) {
        remainSnpIndx[i++] = entry.second;
    }
    std::stable_sort(remainSnpIndx.begin(), remainSnpIndx.end());
}

std::vector<std::string> SummaryFile::readSnpListTxt(std::istream &input,
                                                     const std::string &filename,
                                                     std::map<std::string, int> &snpNameMap,
                                                     double threshold) {
    std::string line;
    std::vector<std::string> snpList;
    int lineNumber = 0;

    while(std::getline(input, line)) {
        lineNumber++;
        std::istringstream lineStream(line);
        std::istream_iterator<std::string> begin(lineStream), end;
        std::vector<std::string> fields(begin, end);
        if(fields.size() != 8) {
            LOGGER.e(0, "the GWAS summary data file [" + filename + "] should be in GCTA-COJO format, line " + std::to_string(lineNumber) + ".");
        }
        if(lineNumber == 1) continue;
        snpList.push_back(fields[0]);
        std::string value = fields[6];
        double pValue = 1.0;
        if(value != "." && value != "NA" && value != "NAN") pValue = atof(value.c_str());
        if(pValue < threshold && snpNameMap.find(fields[0]) == snpNameMap.end()) {
            int size = snpNameMap.size();
            snpNameMap.insert(std::pair<std::string, int>(fields[0], size));
        }
    }
    return snpList;
}

std::vector<std::string> SummaryFile::readSnpListGz(std::istream &input,
                                                    const std::string &filename,
                                                    std::map<std::string, int> &snpNameMap,
                                                    double threshold) {
    std::string token, value;
    std::vector<std::string> snpList;
    int lineNumber = 0;
    const int MAX_LINE_LENGTH = 1024;
    char buffer[MAX_LINE_LENGTH];

    const std::string errorMessage = "Failed to read [" + filename + "]. An error occurs in line ";

    while(1) {
        input.getline(buffer, MAX_LINE_LENGTH, '\n');
        if(input.fail() || !input.good()) break;
        lineNumber++;
        if(lineNumber == 1) continue;
        std::stringstream row(buffer);
        if(!(row >> token)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + buffer);
        snpList.push_back(token);
        for(int i = 0; i < 6; i++)
            if(!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + buffer);
        double pValue = 1.0;
        if(value != "." && value != "NA" && value != "NAN") pValue = atof(value.c_str());
        if(pValue < threshold && snpNameMap.find(token) == snpNameMap.end()) {
            int size = snpNameMap.size();
            snpNameMap.insert(std::pair<std::string, int>(token, size));
        }
    }
    return snpList;
}

template<typename Scalar>
double SummaryFile::readSingleTraitTxt(std::istream &input, const std::string &filename,
                                       const std::map<std::string, int> &idMap,
                                       std::vector<std::string> &snpA1, std::vector<std::string> &snpA2,
                                       Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpFreq,
                                       Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpB,
                                       Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpSe,
                                       Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpPval,
                                       Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpN,
                                       std::vector<bool> &snpFlag) {
    std::string line;
    std::vector<double> variances;
    int lineNumber = 0;

    while(std::getline(input, line)) {
        lineNumber++;
        std::istringstream lineStream(line);
        std::istream_iterator<std::string> begin(lineStream), end;
        std::vector<std::string> fields(begin, end);
        if(fields.size() != 8) {
            LOGGER.e(0, "the GWAS summary data file [" + filename + "] should be in GCTA-COJO format, line " + std::to_string(lineNumber) + ".");
        }
        if(lineNumber == 1) continue;
        const auto iter = idMap.find(fields[0]);
        if(iter == idMap.end()) continue;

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

        if(!missing) {
            const Scalar hValue = 2 * snpFreq(index) * (1 - snpFreq(index));
            const double h = static_cast<double>(hValue);
            const double b = static_cast<double>(snpB(index));
            const double se = static_cast<double>(snpSe(index));
            const double n = static_cast<double>(snpN(index));
            variances.push_back(h * b * b + h * n * se * se);
        }
    }

    return variances.empty() ? 0.0 : CommFunc::median(variances);
}

template<typename Scalar>
double SummaryFile::readSingleTraitGz(std::istream &input, const std::string &filename,
                                      const std::map<std::string, int> &idMap,
                                      std::vector<std::string> &snpA1, std::vector<std::string> &snpA2,
                                      Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpFreq,
                                      Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpB,
                                      Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpSe,
                                      Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpPval,
                                      Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpN,
                                      std::vector<bool> &snpFlag) {
    const int MAX_LINE_LENGTH = 1024;
    char buffer[MAX_LINE_LENGTH];
    std::vector<double> variances;
    int lineNumber = 0;

    const std::string errorMessage = "Failed to read [" + filename + "]. An error occurs in line ";

    while(1) {
        input.getline(buffer, MAX_LINE_LENGTH, '\n');
        if(input.fail() || !input.good()) break;
        lineNumber++;
        if(lineNumber == 1) continue;

        std::istringstream row(buffer);
        std::string snpName, a1, a2;
        if(!(row >> snpName)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + buffer);
        const auto iter = idMap.find(snpName);
        if(iter == idMap.end()) continue;

        const int index = iter->second;
        if(!(row >> a1)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + buffer);
        uppercase_legacy(a1);
        snpA1[index] = a1;
        if(!(row >> a2)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + buffer);
        uppercase_legacy(a2);
        snpA2[index] = a2;

        bool missing = false;
        std::string value;
        if(!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + buffer);
        assignSummaryValue(value, snpFreq(index), missing);
        if(!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + buffer);
        assignSummaryValue(value, snpB(index), missing);
        if(!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + buffer);
        assignSummaryValue(value, snpSe(index), missing);
        if(!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + buffer);
        assignSummaryValue(value, snpPval(index), missing);
        if(!(row >> value)) LOGGER.e(0, errorMessage + std::to_string(lineNumber) + "," + buffer);
        assignSummaryValue(value, snpN(index), missing);
        snpFlag[index] = true;

        if(!missing) {
            const Scalar hValue = 2 * snpFreq(index) * (1 - snpFreq(index));
            const double h = static_cast<double>(hValue);
            const double b = static_cast<double>(snpB(index));
            const double se = static_cast<double>(snpSe(index));
            const double n = static_cast<double>(snpN(index));
            variances.push_back(h * b * b + h * n * se * se);
        }
    }

    return variances.empty() ? 0.0 : CommFunc::median(variances);
}

template double SummaryFile::readSingleTraitTxt<double>(
    std::istream &, const std::string &, const std::map<std::string, int> &,
    std::vector<std::string> &, std::vector<std::string> &,
    Eigen::Matrix<double, Eigen::Dynamic, 1> &, Eigen::Matrix<double, Eigen::Dynamic, 1> &,
    Eigen::Matrix<double, Eigen::Dynamic, 1> &, Eigen::Matrix<double, Eigen::Dynamic, 1> &,
    Eigen::Matrix<double, Eigen::Dynamic, 1> &, std::vector<bool> &);
template double SummaryFile::readSingleTraitTxt<float>(
    std::istream &, const std::string &, const std::map<std::string, int> &,
    std::vector<std::string> &, std::vector<std::string> &,
    Eigen::Matrix<float, Eigen::Dynamic, 1> &, Eigen::Matrix<float, Eigen::Dynamic, 1> &,
    Eigen::Matrix<float, Eigen::Dynamic, 1> &, Eigen::Matrix<float, Eigen::Dynamic, 1> &,
    Eigen::Matrix<float, Eigen::Dynamic, 1> &, std::vector<bool> &);
template double SummaryFile::readSingleTraitGz<double>(
    std::istream &, const std::string &, const std::map<std::string, int> &,
    std::vector<std::string> &, std::vector<std::string> &,
    Eigen::Matrix<double, Eigen::Dynamic, 1> &, Eigen::Matrix<double, Eigen::Dynamic, 1> &,
    Eigen::Matrix<double, Eigen::Dynamic, 1> &, Eigen::Matrix<double, Eigen::Dynamic, 1> &,
    Eigen::Matrix<double, Eigen::Dynamic, 1> &, std::vector<bool> &);
template double SummaryFile::readSingleTraitGz<float>(
    std::istream &, const std::string &, const std::map<std::string, int> &,
    std::vector<std::string> &, std::vector<std::string> &,
    Eigen::Matrix<float, Eigen::Dynamic, 1> &, Eigen::Matrix<float, Eigen::Dynamic, 1> &,
    Eigen::Matrix<float, Eigen::Dynamic, 1> &, Eigen::Matrix<float, Eigen::Dynamic, 1> &,
    Eigen::Matrix<float, Eigen::Dynamic, 1> &, std::vector<bool> &);
