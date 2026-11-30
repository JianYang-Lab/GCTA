#ifndef SUMMARY_FILE_H
#define SUMMARY_FILE_H

#include <istream>
#include <map>
#include <string>
#include <vector>

namespace SummaryFile {
    std::vector<std::string> readSnpListTxt(std::istream &input,
                                            const std::string &filename,
                                            std::map<std::string, int> &snpNameMap,
                                            double threshold);
    std::vector<std::string> readSnpListGz(std::istream &input,
                                           const std::string &filename,
                                           std::map<std::string, int> &snpNameMap,
                                           double threshold);
}

#endif
