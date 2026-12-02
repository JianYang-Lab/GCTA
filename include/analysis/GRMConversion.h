#pragma once

#include <string>

namespace GRMConversion {
void convert(const std::string& grmFile, bool inputBinary,
             const std::string& outputPrefix, bool outputBinary);
}
