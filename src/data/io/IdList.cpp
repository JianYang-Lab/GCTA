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
}
