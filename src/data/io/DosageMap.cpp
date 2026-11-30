#include "data/io/DosageMap.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <sstream>

namespace {

const char *const kReadError =
    "Reading dosage data failed. Please check the format of the map file.";

void readHeader(std::istream &input, bool allowRsqHat) {
    std::string line;
    std::getline(input, line);

    std::vector<std::string> fields;
    const int columnCount = split_legacy_string(line, fields, " \t\n");
    if(columnCount < 7) LOGGER.e(0, kReadError);
    if(fields[6] != "Rsq" && !(allowRsqHat && fields[6] == "Rsq_hat")) LOGGER.e(0, kReadError);
}

bool parseLine(const std::string &line, DosageMap::Mach &map) {
    std::istringstream stream(line);
    const std::string errorString = std::string(kReadError) + "\nError occurs in line: " + stream.str();

    std::string token;
    if(!(stream >> token)) return false;
    map.snpNames.push_back(token);

    if(!(stream >> token)) LOGGER.e(0, errorString);
    map.firstAlleles.push_back(token);
    if(!(stream >> token)) LOGGER.e(0, errorString);
    map.secondAlleles.push_back(token);

    double value = 0.0;
    for(int i = 0; i < 4; i++) {
        if(!(stream >> value)) LOGGER.e(0, errorString);
    }
    map.rsq.push_back(value);
    return true;
}

}

DosageMap::Mach DosageMap::readMach(std::istream &input, const std::string &filename) {
    (void)filename;
    Mach map;
    readHeader(input, true);

    std::string line;
    while(std::getline(input, line)) {
        if(!parseLine(line, map)) break;
    }
    return map;
}

DosageMap::Mach DosageMap::readMachGz(std::istream &input, const std::string &filename) {
    (void)filename;
    Mach map;
    readHeader(input, false);

    std::string line;
    while(true) {
        std::getline(input, line);
        if(input.fail() || !input.good()) break;
        if(!parseLine(line, map)) break;
        if(input.fail() || !input.good()) break;
    }
    return map;
}
