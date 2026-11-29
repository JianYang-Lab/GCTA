#ifndef GRM_CONVERSION_H
#define GRM_CONVERSION_H

#include <string>

namespace GRMConversion {
    void convert(const std::string &grmFile, bool inputBinary,
                 const std::string &outputPrefix, bool outputBinary);
}

#endif
