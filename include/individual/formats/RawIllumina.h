#pragma once

#include <string>

namespace RawIllumina {
void convert(const std::string& summaryFile, const std::string& fileListFile,
             double genCallCutoff, const std::string& outputPrefix);
}
