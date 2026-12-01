#ifndef ID_LIST_H
#define ID_LIST_H

#include <istream>
#include <string>
#include <vector>

namespace IdList {
    // Reads whitespace-separated FID/IID pairs and returns "FID:IID" identifiers.
    // Only the first pair on each line is read; the rest of the line is ignored.
    std::vector<std::string> readIndividualList(std::istream &input);

    // Reads non-empty lines as file prefixes. Returns the kept lines in file order.
    std::vector<std::string> readFilePrefixes(std::istream &input);
}

#endif
