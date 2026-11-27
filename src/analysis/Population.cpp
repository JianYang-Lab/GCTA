#include "analysis/Population.h"

#include "infra/Logger.h"

#include <fstream>
#include <map>
#include <string>
#include <vector>

void Population::writePaa(const std::string &ancestralAlleleFile, const PaaInput &input,
                          const std::string &outputPrefix) {
    std::ifstream ancestralFile(ancestralAlleleFile);
    if(!ancestralFile) LOGGER.e(0, "cannot open the file [" + ancestralAlleleFile + "] to read.");

    LOGGER << "Reading ancestral alleles of the SNPs from [" + ancestralAlleleFile + "]." << std::endl;
    std::vector<std::string> ancestral(input.snpNameMap.size(), ".");
    const auto end = input.snpNameMap.end();
    std::string snp;
    std::string allele = ".";
    int count = 0;
    while(ancestralFile) {
        ancestralFile >> snp;
        if(ancestralFile.eof()) break;
        const auto found = input.snpNameMap.find(snp);
        ancestralFile >> allele;
        if(found != end && allele != ".") {
            ancestral[found->second] = allele;
            count++;
        }
    }
    ancestralFile.close();
    LOGGER << "Ancestral alleles for " << count << " SNPs are included from [" + ancestralAlleleFile + "]." << std::endl;

    LOGGER << "Calculating proportion of ancestral alleles ..." << std::endl;
    const int sampleCount = input.keep.size();
    std::vector<double> homAaRare(sampleCount), homAaCommon(sampleCount);
    std::vector<double> homDaRare(sampleCount), homDaCommon(sampleCount);
    std::vector<double> hetAaRare(sampleCount), hetAaCommon(sampleCount), noMiss(sampleCount);
    for(int i = 0; i < sampleCount; i++) {
        for(int k = 0; k < static_cast<int>(input.include.size()); k++) {
            const int marker = input.include[k];
            if(ancestral[marker] == ".") continue;
            const int sample = input.keep[i];
            if(!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                const double value = input.snp1[marker][sample] + input.snp2[marker][sample];
                if(value < 0.1) {
                    if(input.referenceAlleles[marker] == ancestral[marker]) {
                        if(input.mu[marker] > 1.0) homDaRare[i] += 1.0;
                        else homDaCommon[i] += 1.0;
                    } else {
                        if(input.mu[marker] > 1.0) homAaRare[i] += 1.0;
                        else homAaCommon[i] += 1.0;
                    }
                } else if(value > 1.9) {
                    if(input.referenceAlleles[marker] == ancestral[marker]) {
                        if(input.mu[marker] > 1.0) homAaCommon[i] += 1.0;
                        else homAaRare[i] += 1.0;
                    } else {
                        if(input.mu[marker] > 1.0) homDaCommon[i] += 1.0;
                        else homDaRare[i] += 1.0;
                    }
                } else {
                    if(input.referenceAlleles[marker] == ancestral[marker]) {
                        if(input.mu[marker] > 1.0) hetAaCommon[i] += 1.0;
                        else hetAaRare[i] += 1.0;
                    } else {
                        if(input.mu[marker] > 1.0) hetAaRare[i] += 1.0;
                        else hetAaCommon[i] += 1.0;
                    }
                }
                noMiss[i] += 1.0;
            }
        }
        homAaRare[i] /= noMiss[i];
        homAaCommon[i] /= noMiss[i];
        homDaRare[i] /= noMiss[i];
        homDaCommon[i] /= noMiss[i];
        hetAaRare[i] /= noMiss[i];
        hetAaCommon[i] /= noMiss[i];
        LOGGER << i + 1 << " of " << sampleCount << " individuals.\r";
    }

    const std::string outputFile = outputPrefix + ".paa";
    std::ofstream output(outputFile);
    if(!output) LOGGER.e(0, "cannot open the file [" + outputFile + "] to write.");
    output << "FID\tIID\tNOMISS\tHOM_AA_RARE\tHOM_AA_COMM\tHOM_DA_RARE\tHOM_DA_COMM\tHET_AA_RARE\tHET_AA_COMM" << std::endl;
    for(int i = 0; i < sampleCount; i++) {
        output << input.familyIds[i] << "\t" << input.individualIds[i] << "\t" << noMiss[i]
               << "\t" << homAaRare[i] << "\t" << homAaCommon[i] << "\t" << homDaRare[i]
               << "\t" << homDaCommon[i] << "\t" << hetAaRare[i] << "\t" << hetAaCommon[i] << std::endl;
    }
    output.close();
    LOGGER << "Proportion of ancestral alleles has been saved in file [" + outputFile + "]." << std::endl;
}
