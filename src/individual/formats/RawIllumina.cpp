#include "individual/formats/RawIllumina.h"

#include "infra/Logger.h"

#include <cstdlib>
#include <fstream>
#include <ostream>
#include <string>
#include <vector>

namespace {

int splitFields(const std::string& text, std::vector<std::string>& fields,
                const std::string& separator = "\t ,;\n") {
    if (text.empty()) return 0;
    fields.clear();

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

void writeSample(std::ofstream& ped, const std::string& filename, double cutoff,
                 const std::vector<std::string>& snpNames) {
    std::ifstream input(filename);
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");

    std::string line;
    std::vector<std::string> fields;
    for (int i = 0; i < 2; i++) std::getline(input, line);
    splitFields(line, fields);
    const bool oldVersion = fields[2] == "1.1.9";
    for (int i = 0; i < 3; i++) std::getline(input, line);
    splitFields(line, fields);
    const int snpCount = std::atoi(fields[2].c_str());
    if (snpCount != static_cast<int>(snpNames.size())) {
        LOGGER.e(0, "the number of SNPs specified in the summary data file does not match that in the raw genotype file [" + filename + "].");
    }
    for (int i = 0; i < 6; i++) std::getline(input, line);

    for (int i = 0; i < snpCount; i++) {
        std::getline(input, line);
        splitFields(line, fields);
        if (fields[0] != snpNames[i]) {
            LOGGER.e(0, "the SNP [" + fields[0] + "] specified in the summary data file does not match that in the raw genotype file [" + filename + "]. Has the order of the SNPs been changed?");
        }
        const std::string iid = fields[1];
        const std::string fid = oldVersion ? iid : fields[2];
        char a1;
        char a2;
        double genCall;
        if (oldVersion) {
            a1 = fields[2][0];
            a2 = fields[3][0];
            genCall = std::atof(fields[8].c_str());
        } else {
            genCall = std::atof(fields[3].c_str());
            a1 = fields[6][0];
            a2 = fields[7][0];
        }
        if (genCall < cutoff) a1 = a2 = '0';
        if (i == 0) ped << fid << " " << iid << " -9 -9 -9 -9 ";
        ped << a1 << " " << a2 << " ";
    }
    ped << std::endl;
}

} // namespace

void RawIllumina::convert(const std::string& summaryFile, const std::string& fileListFile,
                          double genCallCutoff, const std::string& outputPrefix) {
    LOGGER << "Reading summary information of the SNPs ..." << std::endl;
    std::ifstream summary(summaryFile);
    if (!summary) LOGGER.e(0, "cannot open the file [" + summaryFile + "] to read.");

    std::vector<std::string> snpNames;
    std::vector<int> chromosomes;
    std::vector<int> positions;
    std::string line;
    std::vector<std::string> fields;
    std::getline(summary, line);
    while (std::getline(summary, line)) {
        splitFields(line, fields);
        int field = 0;
        snpNames.push_back(fields[++field]);
        chromosomes.push_back(std::atoi(fields[++field].c_str()));
        positions.push_back(std::atoi(fields[++field].c_str()));
    }
    const int snpCount = snpNames.size();
    LOGGER << snpCount << " SNPs specified in [" + summaryFile + "]." << std::endl;

    const std::string mapFile = outputPrefix + ".map";
    std::ofstream map(mapFile);
    LOGGER << "Saving PLINK MAP file ..." << std::endl;
    if (!map) LOGGER.e(0, "cannot open the file [" + mapFile + "] to write.");
    for (int i = 0; i < snpCount; i++) {
        map << chromosomes[i] << "\t" << snpNames[i] << "\t0\t" << positions[i] << std::endl;
    }
    map.close();
    LOGGER << "PLINK MAP file has been saved in [" + mapFile + "].\n"
           << std::endl;

    std::ifstream fileList(fileListFile);
    if (!fileList) LOGGER.e(0, "cannot open the file [" + fileListFile + "] to read.");
    std::vector<std::string> filenames;
    while (std::getline(fileList, line)) {
        if (splitFields(line, fields) == 1) filenames.push_back(fields[0]);
    }
    const int sampleCount = filenames.size();
    LOGGER << sampleCount << " raw genotype data filenames specified in [" + fileListFile + "]." << std::endl;

    LOGGER << "Reading the raw genotype files and saving the genotype data in PLINK PED format ..." << std::endl;
    LOGGER << "(SNP genotypes with GenCall rate < " << genCallCutoff << " are regarded as missing)" << std::endl;
    const std::string pedFile = outputPrefix + ".ped";
    std::ofstream ped(pedFile);
    if (!ped) LOGGER.e(0, "cannot open the file [" + pedFile + "] to read.");
    for (int i = 0; i < sampleCount; i++) {
        writeSample(ped, filenames[i], genCallCutoff, snpNames);
        LOGGER << i + 1 << " of " << sampleCount << " files.\r";
    }
    LOGGER << "Genotype data for " << sampleCount << " individuals have been save in the file [" + pedFile + "]." << std::endl;
    ped.close();
}
