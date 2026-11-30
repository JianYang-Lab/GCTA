#ifndef SUMMARY_FILE_H
#define SUMMARY_FILE_H

#include <Eigen/Dense>

#include <istream>
#include <map>
#include <string>
#include <vector>

namespace SummaryFile {
    void initMetaSnpMap(const std::vector<std::string> &snpList,
                        std::map<std::string, int> &snpNameMap,
                        std::vector<std::string> &snpName,
                        std::vector<int> &remainSnp);
    void updateMetaSnp(std::map<std::string, int> &snpNameMap,
                       std::vector<std::string> &snpName,
                       std::vector<int> &snpRemain);
    void updateMtcojoSnpRm(const std::vector<std::string> &adjustedSnps,
                           std::map<std::string, int> &snpIdMap,
                           std::vector<int> &remainSnpIndx);
    std::vector<std::string> readSnpListTxt(std::istream &input,
                                            const std::string &filename,
                                            std::map<std::string, int> &snpNameMap,
                                            double threshold);
    std::vector<std::string> readSnpListGz(std::istream &input,
                                           const std::string &filename,
                                           std::map<std::string, int> &snpNameMap,
                                           double threshold);
    template<typename Scalar>
    double readSingleTraitTxt(std::istream &input, const std::string &filename,
                              const std::map<std::string, int> &idMap,
                              std::vector<std::string> &snpA1, std::vector<std::string> &snpA2,
                              Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpFreq,
                              Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpB,
                              Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpSe,
                              Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpPval,
                              Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpN,
                              std::vector<bool> &snpFlag);
    template<typename Scalar>
    double readSingleTraitGz(std::istream &input, const std::string &filename,
                             const std::map<std::string, int> &idMap,
                             std::vector<std::string> &snpA1, std::vector<std::string> &snpA2,
                             Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpFreq,
                             Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpB,
                             Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpSe,
                             Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpPval,
                             Eigen::Matrix<Scalar, Eigen::Dynamic, 1> &snpN,
                             std::vector<bool> &snpFlag);

    extern template double readSingleTraitTxt<double>(
        std::istream &, const std::string &, const std::map<std::string, int> &,
        std::vector<std::string> &, std::vector<std::string> &,
        Eigen::Matrix<double, Eigen::Dynamic, 1> &, Eigen::Matrix<double, Eigen::Dynamic, 1> &,
        Eigen::Matrix<double, Eigen::Dynamic, 1> &, Eigen::Matrix<double, Eigen::Dynamic, 1> &,
        Eigen::Matrix<double, Eigen::Dynamic, 1> &, std::vector<bool> &);
    extern template double readSingleTraitTxt<float>(
        std::istream &, const std::string &, const std::map<std::string, int> &,
        std::vector<std::string> &, std::vector<std::string> &,
        Eigen::Matrix<float, Eigen::Dynamic, 1> &, Eigen::Matrix<float, Eigen::Dynamic, 1> &,
        Eigen::Matrix<float, Eigen::Dynamic, 1> &, Eigen::Matrix<float, Eigen::Dynamic, 1> &,
        Eigen::Matrix<float, Eigen::Dynamic, 1> &, std::vector<bool> &);
    extern template double readSingleTraitGz<double>(
        std::istream &, const std::string &, const std::map<std::string, int> &,
        std::vector<std::string> &, std::vector<std::string> &,
        Eigen::Matrix<double, Eigen::Dynamic, 1> &, Eigen::Matrix<double, Eigen::Dynamic, 1> &,
        Eigen::Matrix<double, Eigen::Dynamic, 1> &, Eigen::Matrix<double, Eigen::Dynamic, 1> &,
        Eigen::Matrix<double, Eigen::Dynamic, 1> &, std::vector<bool> &);
    extern template double readSingleTraitGz<float>(
        std::istream &, const std::string &, const std::map<std::string, int> &,
        std::vector<std::string> &, std::vector<std::string> &,
        Eigen::Matrix<float, Eigen::Dynamic, 1> &, Eigen::Matrix<float, Eigen::Dynamic, 1> &,
        Eigen::Matrix<float, Eigen::Dynamic, 1> &, Eigen::Matrix<float, Eigen::Dynamic, 1> &,
        Eigen::Matrix<float, Eigen::Dynamic, 1> &, std::vector<bool> &);
}

#endif
