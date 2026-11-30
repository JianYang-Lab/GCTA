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
    std::vector<std::string> removeFreqDiffSnps(
        const std::vector<std::string> &metaSnpName,
        const std::vector<int> &metaSnpRemain,
        const std::map<std::string, int> &snpNameMap,
        const std::vector<double> &refFreq,
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> &metaFreq,
        const std::vector<std::vector<bool>> &snpFlag,
        int ntrait, double freqThresh, const std::string &outfileName);
    template<typename Scalar>
    std::vector<std::string> removeBadSnps(
        const std::vector<std::string> &snpName,
        const std::vector<int> &snpRemain,
        const std::vector<std::vector<bool>> &snpFlag,
        std::vector<std::vector<std::string>> &snpA1,
        std::vector<std::vector<std::string>> &snpA2,
        Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> &snpFreq,
        Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> &snpB,
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> &snpSe,
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> &snpPval,
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> &snpN,
        const std::map<std::string, int> &plinkSnpNameMap,
        const std::vector<std::string> &snpRefA1,
        const std::vector<std::string> &snpRefA2,
        int ntarget, int ncovar, const std::string &outfileName);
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

    extern template std::vector<std::string> removeFreqDiffSnps<double>(
        const std::vector<std::string> &, const std::vector<int> &,
        const std::map<std::string, int> &, const std::vector<double> &,
        const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &,
        const std::vector<std::vector<bool>> &, int, double, const std::string &);
    extern template std::vector<std::string> removeFreqDiffSnps<float>(
        const std::vector<std::string> &, const std::vector<int> &,
        const std::map<std::string, int> &, const std::vector<double> &,
        const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic> &,
        const std::vector<std::vector<bool>> &, int, double, const std::string &);
    extern template std::vector<std::string> removeBadSnps<double>(
        const std::vector<std::string> &, const std::vector<int> &,
        const std::vector<std::vector<bool>> &, std::vector<std::vector<std::string>> &,
        std::vector<std::vector<std::string>> &,
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &,
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &,
        const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &,
        const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &,
        const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &,
        const std::map<std::string, int> &, const std::vector<std::string> &,
        const std::vector<std::string> &, int, int, const std::string &);
    extern template std::vector<std::string> removeBadSnps<float>(
        const std::vector<std::string> &, const std::vector<int> &,
        const std::vector<std::vector<bool>> &, std::vector<std::vector<std::string>> &,
        std::vector<std::vector<std::string>> &,
        Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic> &,
        Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic> &,
        const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic> &,
        const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic> &,
        const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic> &,
        const std::map<std::string, int> &, const std::vector<std::string> &,
        const std::vector<std::string> &, int, int, const std::string &);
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
