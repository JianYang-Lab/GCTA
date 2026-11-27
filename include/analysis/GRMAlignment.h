#ifndef GRM_ALIGNMENT_H
#define GRM_ALIGNMENT_H

#include "data/io/DenseGRM.h"

#include <string>
#include <vector>

namespace GRMAlignment {
    struct Source {
        std::string prefix;
        std::vector<std::string> ids;
        DenseGRM::MatrixData data;
    };

    std::vector<DenseGRM::MatrixData> write(
        const std::vector<Source> &sources,
        const std::vector<std::string> &familyIds,
        const std::vector<std::string> &individualIds,
        const std::vector<int> &keep);
}

#endif
