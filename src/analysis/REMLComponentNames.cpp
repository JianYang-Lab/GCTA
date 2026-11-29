#include "analysis/REMLComponentNames.h"

#include <string>
#include <vector>

namespace {

std::string componentSuffix(int index, int count) {
    return count == 1 ? std::string() : std::to_string(index + 1);
}

void appendGenetic(std::vector<std::string> &varianceNames,
                   std::vector<std::string> &heritabilityNames,
                   const std::string &name) {
    varianceNames.push_back(name);
    heritabilityNames.push_back(name + "/Vp");
}

}

void REMLComponentNames::appendUnivariate(
    std::vector<std::string> &varianceNames,
    std::vector<std::string> &heritabilityNames, int grmCount,
    int quantitativeEnvironmentCount, int categoricalEnvironmentCount) {
    for(int i = 0; i < grmCount; i++) {
        appendGenetic(varianceNames, heritabilityNames,
                      "V(G" + componentSuffix(i, grmCount) + ")");
    }
    for(int j = 0; j < quantitativeEnvironmentCount; j++) {
        for(int i = 0; i < grmCount; i++) {
            appendGenetic(varianceNames, heritabilityNames,
                          "V(G" + componentSuffix(i, grmCount) + "xqE"
                              + componentSuffix(j,
                                                quantitativeEnvironmentCount)
                              + ")");
        }
    }
    for(int j = 0; j < categoricalEnvironmentCount; j++) {
        for(int i = 0; i < grmCount; i++) {
            appendGenetic(varianceNames, heritabilityNames,
                          "V(G" + componentSuffix(i, grmCount) + "xE"
                              + componentSuffix(j,
                                                categoricalEnvironmentCount)
                              + ")");
        }
    }
    varianceNames.push_back("V(e)");
}
