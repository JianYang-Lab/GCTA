#include "data/io/SummaryFile.h"

#include "infra/Logger.h"

#include <cstdlib>
#include <iterator>
#include <sstream>
#include <utility>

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
