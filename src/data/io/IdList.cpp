#include "data/io/IdList.h"

namespace IdList {
    std::vector<std::string> readIndividualList(std::istream &input) {
        std::vector<std::string> ids;
        std::string token, id;
        while (input) {
            input >> token;
            if (input.eof()) break;
            id = token + ":";
            input >> token;
            id += token;
            ids.push_back(id);
            std::getline(input, token);
        }
        return ids;
    }

    std::vector<std::string> readFilePrefixes(std::istream &input) {
        std::vector<std::string> prefixes;
        std::string line;
        while (std::getline(input, line)) {
            if (!line.empty()) prefixes.push_back(line);
        }
        return prefixes;
    }
}
