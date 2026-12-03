#include "analysis/population/GeneticDistance.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

int splitHapMapFields(const std::string& text, std::vector<std::string>& fields) {
    if (text.empty()) return 0;
    fields.clear();

    const std::string separator = " ,\t;\n";
    bool looking = false;
    std::string field;
    std::string symbolPool = "`1234567890-=~!@#$%^&*()_+qwertyuiop[]\\asdfghjkl;'zxcvbnm,./QWERTYUIOP{}|ASDFGHJKL:\"ZXCVBNM<>? \t\n";
    for (char value : separator) {
        const auto position = symbolPool.find(value);
        if (position != std::string::npos) symbolPool.erase(symbolPool.begin() + position);
    }
    for (char value : text) {
        if (symbolPool.find(value) != std::string::npos) {
            if (!looking) looking = true;
            field += value;
        } else if (looking) {
            looking = false;
            fields.push_back(field);
            field.clear();
        }
    }
    if (looking) fields.push_back(field);
    return fields.size();
}

} // namespace

std::vector<GeneticDistance::Marker> GeneticDistance::readPlinkBim(const std::string& bimFile) {
    int chromosome = 0;
    std::string name;
    double geneticDistance = 0.0;
    int position = 0;
    std::string allele1;
    std::string allele2;

    std::ifstream input(bimFile.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + bimFile + "] to read.");
    LOGGER << "Reading PLINK BIM file from [" + bimFile + "]." << std::endl;

    std::vector<Marker> markers;
    while (input) {
        input >> chromosome;
        if (input.eof()) break;
        input >> name;
        input >> geneticDistance;
        input >> position;
        input >> allele1;
        toUpper(allele1);
        input >> allele2;
        toUpper(allele2);
        markers.push_back({chromosome, name, position, allele1, allele2});
    }
    input.close();
    LOGGER << markers.size() << " SNPs to be included from [" + bimFile + "]." << std::endl;

    std::map<std::string, int> nameMap;
    for (std::size_t i = 0; i < markers.size(); i++) {
        if (nameMap.find(markers[i].name) != nameMap.end()) {
            LOGGER << "Warning: Duplicated SNP ID \"" + markers[i].name + "\" ";
            std::stringstream renamed;
            renamed << markers[i].name << "_" << i + 1;
            markers[i].name = renamed.str();
            LOGGER << "has been changed to \"" + markers[i].name + "\"\n.";
        }
        nameMap.insert(std::pair<std::string, int>(markers[i].name, i));
    }
    return markers;
}

void GeneticDistance::writeHapMap(const std::string& mapPrefix, int autosomeCount,
                                  const std::vector<Marker>& markers,
                                  const std::string& outputPrefix) {
    std::vector<std::vector<std::vector<double>>> hapMap(autosomeCount);
    for (int i = 0; i < autosomeCount; i++) {
        std::stringstream filename;
        filename << mapPrefix << i + 1 << "_CEU_b36.txt";
        std::ifstream input(filename.str());
        if (!input) LOGGER.e(0, "cannot open the HAPMAP genetic map file " + filename.str() + ".");

        hapMap[i].resize(2);
        std::string line;
        std::vector<std::string> fields;
        std::getline(input, line);
        while (std::getline(input, line)) {
            if (splitHapMapFields(line, fields) < 3) continue;
            hapMap[i][0].push_back(std::atof(fields[0].c_str()));
            hapMap[i][1].push_back(std::atof(fields[1].c_str()));
        }
    }

    std::vector<double> distances(markers.size());
    const int numMarkers = static_cast<int>(markers.size());
    for (int i = 0; i < numMarkers; i++) {
        if (i == 0 || markers[i - 1].chromosome != markers[i].chromosome) {
            distances[i] = 0.0;
            continue;
        }
        const int chromosome = markers[i].chromosome - 1;
        auto first = std::upper_bound(hapMap[chromosome][0].begin(), hapMap[chromosome][0].end(),
                                      markers[i - 1].position);
        auto second = std::upper_bound(hapMap[chromosome][0].begin(), hapMap[chromosome][0].end(),
                                       markers[i].position);
        if (first == hapMap[chromosome][0].end() || second == hapMap[chromosome][0].end()) {
            distances[i] = markers[i].position - markers[i - 1].position;
            continue;
        }

        int firstPosition = first - hapMap[chromosome][0].begin();
        const int secondPosition = second - hapMap[chromosome][0].begin();
        double previous = markers[i - 1].position;
        while (firstPosition < secondPosition) {
            distances[i] += (hapMap[chromosome][0][firstPosition] - previous) *
                            hapMap[chromosome][1][firstPosition - 1];
            previous = hapMap[chromosome][0][firstPosition];
            firstPosition++;
        }
        distances[i] += (markers[i].position - previous) * hapMap[chromosome][1][firstPosition - 1];
    }

    const std::string outputFile = outputPrefix + ".genetdst";
    std::ofstream output(outputFile);
    if (!output) LOGGER.e(0, "cannot open file " + outputFile + " to write.");
    for (std::size_t i = 0; i < markers.size(); i++) {
        output << markers[i].chromosome << "\t" << markers[i].name << "\t"
               << distances[i] * 1e-6 << "\t" << markers[i].position << "\t"
               << markers[i].allele1 << "\t" << markers[i].allele2 << std::endl;
    }
    output.close();
    LOGGER << "Genetic distances have been created, and been saved in [" + outputFile + "]." << std::endl;
}
