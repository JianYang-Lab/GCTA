#ifndef DOSAGE_MAP_H
#define DOSAGE_MAP_H

#include <istream>
#include <string>
#include <vector>

namespace DosageMap {
    struct Mach {
        std::vector<std::string> snpNames;
        std::vector<std::string> firstAlleles;
        std::vector<std::string> secondAlleles;
        std::vector<double> rsq;
    };

    Mach readMach(std::istream &input, const std::string &filename);
    Mach readMachGz(std::istream &input, const std::string &filename);
}

#endif
