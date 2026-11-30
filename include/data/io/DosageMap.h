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

    struct MachFilter {
        std::map<std::string, int> keep;
        std::map<std::string, int> blup;
        std::map<std::string, int> remove;
        bool keepEnabled = false;
        bool blupEnabled = false;
        bool removeEnabled = false;
    };

    struct MachIndividuals {
        std::vector<std::string> familyIds;
        std::vector<std::string> individualIds;
        std::vector<std::string> ids;
        std::vector<int> selected;
    };

    struct MachDosage {
        std::vector<std::vector<float>> values;
        bool missing = false;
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
    MachFilter readMachFilter(const std::string &keepFile,
                              const std::string &removeFile,
                              const std::string &blupFile);
    MachIndividuals readMachIndividuals(std::istream &input, const MachFilter &filter);
    MachDosage readMachDosage(std::istream &input, int snpCount,
                              const std::vector<int> &snpMask, int retainedSnpCount,
                              const std::vector<int> &selected);
    Beagle readBeagle(std::istream &input, const std::string &filename);
    // Reads the BEAGLE header's sample IDs after the first three columns, then
    // the per-SNP dosage rows. Both use the legacy 10 MB line buffer, and a
    // final unterminated dosage row is dropped.
    std::vector<std::string> readBeagleSamples(std::istream &input);
    std::vector<std::vector<float>> readBeagleDosage(
        std::istream &input, const std::vector<std::string> &snpNames,
        const std::vector<int> &snpMask, const std::vector<int> &individualMask,
        int retainedSnpCount, int retainedIndividualCount);
    RsqUpdate readRsq(std::istream &input,
                      const std::map<std::string, int> &snpNameMap,
                      int snpCount);
    RsqFilter filterRsq(const std::map<std::string, int> &snpNameMap,
                        const std::vector<double> &impRsq,
                        double cutoff);
}

#endif
