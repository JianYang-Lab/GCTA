#include "data/io/DosageMap.h"

#include "data/io/IdList.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <istream>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

const char* const kReadError =
    "Reading dosage data failed. Please check the format of the map file.";

void readHeader(std::istream& input, bool allowRsqHat) {
    std::string line;
    std::getline(input, line);

    std::vector<std::string> fields;
    const int columnCount = split_legacy_string(line, fields, " \t\n");
    if (columnCount < 7) LOGGER.e(0, kReadError);
    if (fields[6] != "Rsq" && !(allowRsqHat && fields[6] == "Rsq_hat")) LOGGER.e(0, kReadError);
}

bool parseLine(const std::string& line, DosageMap::Mach& map) {
    std::istringstream stream(line);
    const std::string errorString = std::string(kReadError) + "\nError occurs in line: " + stream.str();

    std::string token;
    if (!(stream >> token)) return false;
    map.snpNames.push_back(token);

    if (!(stream >> token)) LOGGER.e(0, errorString);
    map.firstAlleles.push_back(token);
    if (!(stream >> token)) LOGGER.e(0, errorString);
    map.secondAlleles.push_back(token);

    double value = 0.0;
    for (int i = 0; i < 4; i++) {
        if (!(stream >> value)) LOGGER.e(0, errorString);
    }
    map.rsq.push_back(value);
    return true;
}

} // namespace

DosageMap::Mach DosageMap::readMach(std::istream& input, const std::string& filename) {
    (void)filename;
    Mach map;
    readHeader(input, true);

    std::string line;
    while (std::getline(input, line)) {
        if (!parseLine(line, map)) break;
    }
    return map;
}

DosageMap::Mach DosageMap::readMachGz(std::istream& input, const std::string& filename) {
    (void)filename;
    Mach map;
    readHeader(input, false);

    std::string line;
    while (true) {
        std::getline(input, line);
        if (input.fail() || !input.good()) break;
        if (!parseLine(line, map)) break;
        if (input.fail() || !input.good()) break;
    }
    return map;
}

namespace {
std::map<std::string, int> readIdMap(const std::string& filename, bool& enabled) {
    std::map<std::string, int> ids;
    if (filename.empty()) return ids;
    enabled = true;
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    const std::vector<std::string> pairs = IdList::readIndividualList(input);
    for (size_t index = 0; index < pairs.size(); index++) {
        ids.insert(std::make_pair(pairs[index], static_cast<int>(index)));
    }
    return ids;
}
} // namespace

DosageMap::MachFilter DosageMap::readMachFilter(const std::string& keepFile,
                                                const std::string& removeFile,
                                                const std::string& blupFile) {
    MachFilter filter;
    filter.keep = readIdMap(keepFile, filter.keepEnabled);
    filter.blup = readIdMap(blupFile, filter.blupEnabled);
    filter.remove = readIdMap(removeFile, filter.removeEnabled);
    return filter;
}

DosageMap::MachIndividuals DosageMap::readMachIndividuals(std::istream& input, const MachFilter& filter) {
    MachIndividuals individuals;
    std::string line_text, str_buf, id_buf;
    std::vector<std::string> vs_buf;
    while (std::getline(input, line_text)) {
        bool kp_flag = true;
        std::stringstream ss(line_text);
        if (!(ss >> str_buf)) break;
        const int separator_pos = split_legacy_string(str_buf, vs_buf, ">");
        if (separator_pos > 1) {
            if (vs_buf[0].empty()) LOGGER.e(0, "the family ID of the individual [" + str_buf + "] is missing.");
            else vs_buf[0].erase(vs_buf[0].end() - 1);
        } else if (separator_pos == 1) {
            vs_buf.push_back(vs_buf[0]);
        } else {
            break;
        }
        id_buf = vs_buf[0] + ":" + vs_buf[1];
        if (filter.keepEnabled && filter.keep.find(id_buf) == filter.keep.end()) kp_flag = false;
        if (kp_flag && filter.blupEnabled && filter.blup.find(id_buf) == filter.blup.end()) kp_flag = false;
        if (kp_flag && filter.removeEnabled && filter.remove.find(id_buf) != filter.remove.end()) kp_flag = false;
        if (kp_flag) {
            individuals.selected.push_back(1);
            individuals.familyIds.push_back(vs_buf[0]);
            individuals.individualIds.push_back(vs_buf[1]);
            individuals.ids.push_back(id_buf);
        } else {
            individuals.selected.push_back(0);
        }
    }
    return individuals;
}

DosageMap::MachDosage DosageMap::readMachDosage(std::istream& input, int snpCount,
                                                const std::vector<int>& snpMask, int retainedSnpCount,
                                                const std::vector<int>& selected) {
    MachDosage dosage;
    dosage.values.assign(std::count(selected.begin(), selected.end(), 1),
                         std::vector<float>(retainedSnpCount));
    std::string line_text, str_buf;
    int k = 0;
    for (size_t line = 0; line < selected.size(); line++) {
        std::getline(input, line_text);
        if (selected[line] == 0) continue;
        std::stringstream ss(line_text);
        if (!(ss >> str_buf)) break;
        if (!(ss >> str_buf)) break;
        int j = 0;
        for (int i = 0; i < snpCount; i++) {
            ss >> str_buf;
            double dosage_value = std::atof(str_buf.c_str());
            if (str_buf == "X" || str_buf == "NA") {
                if (!dosage.missing) {
                    LOGGER << "Warning: missing values detected in the dosage data." << std::endl;
                    dosage.missing = true;
                }
                dosage_value = 1e6;
            }
            if (snpMask[i]) dosage.values[k][j++] = dosage_value;
        }
        k++;
    }
    return dosage;
}

DosageMap::Beagle DosageMap::readBeagle(std::istream& input, const std::string& filename) {
    Beagle map;
    const std::string errorPrefix =
        "Reading SNP summary information filed? Please check the format of [" + filename + "].";
    char line_buffer[1000];

    input.getline(line_buffer, sizeof(line_buffer), '\n'); // skip the header
    while (true) {
        input.getline(line_buffer, sizeof(line_buffer), '\n');
        if (input.fail() || !input.good()) break;

        std::istringstream stream(line_buffer);
        const std::string errorString = errorPrefix + "\nError line: " + stream.str();

        int value = 0;
        if (!(stream >> value)) LOGGER.e(0, errorString);
        map.chromosomes.push_back(value);
        std::string token;
        if (!(stream >> token)) LOGGER.e(0, errorString);
        map.snpNames.push_back(token);
        if (!(stream >> value)) LOGGER.e(0, errorString);
        map.positions.push_back(value);
        if (!(stream >> token)) LOGGER.e(0, errorString);
        map.firstAlleles.push_back(token);
        if (!(stream >> token)) LOGGER.e(0, errorString);
        map.secondAlleles.push_back(token);
        for (int i = 0; i < 3; i++) {
            if (!(stream >> token)) LOGGER.e(0, errorString);
        }

        double rsq = 0.0;
        for (int i = 0; i < 3; i++) {
            if (!(stream >> rsq)) LOGGER.e(0, errorString);
        }
        map.rsq.push_back(rsq);
        for (int i = 0; i < 2; i++) {
            if (!(stream >> rsq)) LOGGER.e(0, errorString);
        }
        if (stream >> rsq) LOGGER.e(0, errorString);
    }
    return map;
}

namespace {
constexpr int kDosageLineLength = 10000000;
}

std::vector<std::string> DosageMap::readBeagleSamples(std::istream& input) {
    std::vector<char> line_buffer(kDosageLineLength);
    input.getline(line_buffer.data(), kDosageLineLength, '\n');
    std::stringstream ss(line_buffer.data());
    std::string str_buf;
    for (int i = 0; i < 3; i++) ss >> str_buf;
    std::vector<std::string> ids;
    while (ss >> str_buf) ids.push_back(str_buf);
    return ids;
}

std::vector<std::vector<float>> DosageMap::readBeagleDosage(
    std::istream& input, const std::vector<std::string>& snpNames,
    const std::vector<int>& snpMask, const std::vector<int>& individualMask,
    int retainedSnpCount, int retainedIndividualCount) {
    std::vector<char> line_buffer(kDosageLineLength);
    std::vector<std::vector<float>> values(retainedIndividualCount,
                                           std::vector<float>(retainedSnpCount));
    std::string str_buf;
    const int individualCount = individualMask.size();
    int line = 0, individualIndex = 0;
    double dosage_value = 0.0;
    while (true) {
        input.getline(line_buffer.data(), kDosageLineLength, '\n');
        if (input.fail() || !input.good()) break;
        if (!snpMask[line++]) continue;
        std::stringstream ss(line_buffer.data());
        ss >> str_buf;
        if (str_buf != snpNames[line - 1]) {
            std::stringstream errmsg;
            errmsg << "the " << line << " th SNP [" + snpNames[line - 1] + "] in the summary file doesn't match to that in the dosage file." << std::endl;
            LOGGER.e(0, errmsg.str());
        }
        ss >> str_buf >> str_buf;
        int j = 0;
        for (int i = 0; i < individualCount; i++) {
            ss >> dosage_value;
            if (individualMask[i]) values[j++][individualIndex] = dosage_value;
        }
        individualIndex++;
    }
    return values;
}

DosageMap::RsqUpdate DosageMap::readRsq(
    std::istream& input,
    const std::map<std::string, int>& snpNameMap,
    int snpCount) {
    RsqUpdate update;
    update.values.resize(snpCount, 0.0);
    std::string name;
    while (input) {
        input >> name;
        if (input.eof()) break;
        const auto found = snpNameMap.find(name);
        std::string value;
        input >> value;
        const double rsq = std::atof(value.c_str());
        if (found != snpNameMap.end()) {
            if (rsq > 2.0 || rsq < 0.0)
                LOGGER.e(0, "invalid value of imputation Rsq for the SNP " + name + ".");
            update.values[found->second] = rsq;
            update.updated++;
        }
        std::getline(input, value);
    }
    return update;
}

DosageMap::RsqFilter DosageMap::filterRsq(
    const std::map<std::string, int>& snpNameMap,
    const std::vector<double>& impRsq,
    double cutoff) {
    RsqFilter filter;
    std::map<std::string, int>::const_iterator iter, end = snpNameMap.end();
    for (iter = snpNameMap.begin(); iter != end; iter++) {
        if (impRsq[iter->second] < cutoff) continue;
        filter.snpNameMap.insert(*iter);
        filter.include.push_back(iter->second);
    }
    if (filter.include.empty()) LOGGER.e(0, "no SNP is retained for analysis.");
    std::stable_sort(filter.include.begin(), filter.include.end());
    return filter;
}
