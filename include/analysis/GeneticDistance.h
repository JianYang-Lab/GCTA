#ifndef GENETIC_DISTANCE_H
#define GENETIC_DISTANCE_H

#include <string>
#include <vector>

namespace GeneticDistance {
    struct Marker {
        int chromosome;
        std::string name;
        int position;
        std::string allele1;
        std::string allele2;
    };

    std::vector<Marker> readPlinkBim(const std::string &bimFile);

    void writeHapMap(const std::string &mapPrefix, int autosomeCount,
                     const std::vector<Marker> &markers, const std::string &outputPrefix);
}

#endif
