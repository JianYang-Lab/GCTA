#ifndef GRM_MERGE_H
#define GRM_MERGE_H

#include "data/io/DenseGRM.h"

#include <iosfwd>
#include <string>
#include <vector>

namespace GRMMerge {
    struct Source {
        std::vector<std::string> ids;
        DenseGRM::MatrixData data;
    };

    std::vector<std::string> readFileNames(std::istream &input);

    DenseGRM::MatrixData merge(const std::vector<Source> &sources,
                               const std::vector<std::string> &commonIds);
}

#endif
