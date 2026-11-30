#ifndef DOSAGE_MAP_H
#define DOSAGE_MAP_H

#include <istream>
#include <map>
#include <string>
#include <vector>

namespace DosageMap {
    struct Mach {
        std::vector<std::string> snpNames;
        std::vector<std::string> firstAlleles;
        std::vector<std::string> secondAlleles;
        std::vector<double> rsq;
    };

    struct Beagle {
        std::vector<int> chromosomes;
        std::vector<std::string> snpNames;
        std::vector<int> positions;
        std::vector<std::string> firstAlleles;
        std::vector<std::string> secondAlleles;
        std::vector<double> rsq;
    };

    struct RsqUpdate {
        std::vector<double> values;
        int updated = 0;
    };

    struct RsqFilter {
        std::map<std::string, int> snpNameMap;
        std::vector<int> include;
    };

    Mach readMach(std::istream &input, const std::string &filename);
    Mach readMachGz(std::istream &input, const std::string &filename);
    Beagle readBeagle(std::istream &input, const std::string &filename);
    RsqUpdate readRsq(std::istream &input,
                      const std::map<std::string, int> &snpNameMap,
                      int snpCount);
    RsqFilter filterRsq(const std::map<std::string, int> &snpNameMap,
                        const std::vector<double> &impRsq,
                        double cutoff);
}

#endif
