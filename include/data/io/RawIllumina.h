#ifndef RAW_ILLUMINA_H
#define RAW_ILLUMINA_H

#include <string>

namespace RawIllumina {
    void convert(const std::string &summaryFile, const std::string &fileListFile,
                 double genCallCutoff, const std::string &outputPrefix);
}

#endif
