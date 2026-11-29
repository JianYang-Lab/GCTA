#ifndef GRM_MERGE_H
#define GRM_MERGE_H

#include "data/io/DenseGRM.h"

#include <iosfwd>
#include <map>
#include <string>
#include <vector>

namespace GRMMerge {
    struct Source {
        std::vector<std::string> ids;
        DenseGRM::MatrixData data;
    };

    struct IdFile {
        std::vector<std::string> familyIds;
        std::vector<std::string> individualIds;
        std::vector<std::string> ids;
    };

    struct Samples {
        std::vector<std::string> familyIds;
        std::vector<std::string> individualIds;
        std::vector<int> keep;
        std::map<std::string, int> idMap;
    };

    std::vector<std::string> readFileNames(std::istream &input);
    std::vector<std::string> readFileList(const std::string &grmListFile, bool outLog);
    IdFile readIds(const std::string &grmFile, bool outIdLog, Samples &samples);

    DenseGRM::MatrixData merge(const std::vector<Source> &sources,
                               const std::vector<std::string> &commonIds);
    void merge(const std::string &grmListFile, bool binary,
               const std::string &outputPrefix, bool outputBinary);
}

#endif
