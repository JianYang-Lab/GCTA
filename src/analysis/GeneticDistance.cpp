#include "analysis/GeneticDistance.h"

#include "infra/Logger.h"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

int splitFields(const std::string &text, std::vector<std::string> &fields) {
    if(text.empty()) return 0;
    fields.clear();

    const std::string separator = " ,\t;\n";
    bool looking = false;
    std::string field;
    std::string symbolPool = "`1234567890-=~!@#$%^&*()_+qwertyuiop[]\\asdfghjkl;'zxcvbnm,./QWERTYUIOP{}|ASDFGHJKL:\"ZXCVBNM<>? \t\n";
    for(char value : separator) {
        const auto position = symbolPool.find(value);
        if(position != std::string::npos) symbolPool.erase(symbolPool.begin() + position);
    }
    for(char value : text) {
        if(symbolPool.find(value) != std::string::npos) {
            if(!looking) looking = true;
            field += value;
        } else if(looking) {
            looking = false;
            fields.push_back(field);
            field.clear();
        }
    }
    if(looking) fields.push_back(field);
    return fields.size();
}

}

void GeneticDistance::writeHapMap(const std::string &mapPrefix, int autosomeCount,
                                  const std::vector<Marker> &markers,
                                  const std::string &outputPrefix) {
    std::vector<std::vector<std::vector<double>>> hapMap(autosomeCount);
    for(int i = 0; i < autosomeCount; i++) {
        std::stringstream filename;
        filename << mapPrefix << i + 1 << "_CEU_b36.txt";
        std::ifstream input(filename.str());
        if(!input) LOGGER.e(0, "cannot open the HAPMAP genetic map file " + filename.str() + ".");

        hapMap[i].resize(2);
        std::string line;
        std::vector<std::string> fields;
        std::getline(input, line);
        while(std::getline(input, line)) {
            if(splitFields(line, fields) < 3) continue;
            hapMap[i][0].push_back(std::atof(fields[0].c_str()));
            hapMap[i][1].push_back(std::atof(fields[1].c_str()));
        }
    }

    std::vector<double> distances(markers.size());
    for(int i = 0; i < static_cast<int>(markers.size()); i++) {
        if(i == 0 || markers[i - 1].chromosome != markers[i].chromosome) {
            distances[i] = 0.0;
            continue;
        }
        const int chromosome = markers[i].chromosome - 1;
        auto first = std::upper_bound(hapMap[chromosome][0].begin(), hapMap[chromosome][0].end(),
                                      markers[i - 1].position);
        auto second = std::upper_bound(hapMap[chromosome][0].begin(), hapMap[chromosome][0].end(),
                                       markers[i].position);
        if(first == hapMap[chromosome][0].end() || second == hapMap[chromosome][0].end()) {
            distances[i] = markers[i].position - markers[i - 1].position;
            continue;
        }

        int firstPosition = first - hapMap[chromosome][0].begin();
        const int secondPosition = second - hapMap[chromosome][0].begin();
        double previous = markers[i - 1].position;
        while(firstPosition < secondPosition) {
            distances[i] += (hapMap[chromosome][0][firstPosition] - previous) *
                hapMap[chromosome][1][firstPosition - 1];
            previous = hapMap[chromosome][0][firstPosition];
            firstPosition++;
        }
        distances[i] += (markers[i].position - previous) * hapMap[chromosome][1][firstPosition - 1];
    }

    const std::string outputFile = outputPrefix + ".genetdst";
    std::ofstream output(outputFile);
    if(!output) LOGGER.e(0, "cannot open file " + outputFile + " to write.");
    for(int i = 0; i < static_cast<int>(markers.size()); i++) {
        output << markers[i].chromosome << "\t" << markers[i].name << "\t"
               << distances[i] * 1e-6 << "\t" << markers[i].position << "\t"
               << markers[i].allele1 << "\t" << markers[i].allele2 << std::endl;
    }
    output.close();
    LOGGER << "Genetic distances have been created, and been saved in [" + outputFile + "]." << std::endl;
}
