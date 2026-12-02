#include "analysis/ld/LDRegion.h"

#include "analysis/ld/LDScore.h"

#include "infra/Logger.h"

#include <algorithm>
#include <fstream>
#include <ostream>
#include <string>
#include <vector>

LDRegion::Score LDRegion::readScore(std::ifstream& input, const std::string& filename) {
    std::string line;
    int count = 0;
    std::getline(input, line);
    while (std::getline(input, line)) {
        if (line.size() > 0) count++;
    }
    input.close();
    input.open(filename.c_str());

    Score score;
    score.count = count;
    score.snpNames.resize(count);
    score.chromosomes.resize(count);
    score.positions.resize(count);
    score.mu.resize(count);
    score.meanRsq.resize(count);
    score.snpNum.resize(count);
    score.maxRsq.resize(count);
    score.ldscore.resize(count);

    int i = 0;
    std::getline(input, line);
    while (input) {
        input >> line;
        if (input.eof() || line.size() < 1) break;
        score.snpNames[i] = line;
        if (!(input >> score.chromosomes[i])) LOGGER.e(0, "in the file [" + filename + "].");
        if (!(input >> score.positions[i])) LOGGER.e(0, "in the file [" + filename + "].");
        if (!(input >> score.mu[i])) LOGGER.e(0, "in the file [" + filename + "].");
        score.mu[i] *= 2.0;
        if (!(input >> score.meanRsq[i])) LOGGER.e(0, "in the file [" + filename + "].");
        if (!(input >> score.snpNum[i])) LOGGER.e(0, "in the file [" + filename + "].");
        if (!(input >> score.maxRsq[i])) LOGGER.e(0, "in the file [" + filename + "].");
        if (!(input >> score.ldscore[i])) LOGGER.e(0, "in the file [" + filename + "].");
        std::getline(input, line);
        i++;
    }
    input.close();
    return score;
}

LDRegion::Partitions LDRegion::partition(const LDScore::Input& input, int segmentBp, int windowSnp) {
    const unsigned long numMarker = input.include.size();
    Partitions result;
    result.primary.push_back(0);
    bool chromosomeStart = true;
    int previousLength = 0;
    for (unsigned long i = 1, j = 0; i < numMarker; i++) {
        if (i == numMarker - 1) {
            if (!chromosomeStart && previousLength < 0.5 * windowSnp) result.primary[j - 1] = result.primary[j] = numMarker - 1;
            else result.primary.push_back(numMarker - 1);
        } else if (input.chromosomes[input.include[i]] != input.chromosomes[input.include[result.primary[j]]]) {
            if (!chromosomeStart && previousLength < 0.5 * windowSnp) {
                result.primary[j - 1] = i - 1;
                result.primary[j] = i;
            } else {
                result.primary.push_back(i - 1);
                j++;
                result.primary.push_back(i);
                j++;
            }
            chromosomeStart = true;
        } else if ((input.positions[input.include[i]] - input.positions[input.include[result.primary[j]]] > segmentBp) &&
                   (i - result.primary[j] > static_cast<unsigned long>(windowSnp))) {
            previousLength = i - result.primary[j];
            chromosomeStart = false;
            result.primary.push_back(i - 1);
            j++;
            result.primary.push_back(i);
            j++;
        }
    }
    std::stable_sort(result.primary.begin(), result.primary.end());
    result.primary.erase(std::unique(result.primary.begin(), result.primary.end()), result.primary.end());

    for (unsigned long i = 1; i < result.primary.size() && result.primary.size() > 2; i++) {
        if (input.chromosomes[input.include[result.primary[i - 1]]] == input.chromosomes[input.include[result.primary[i]]] &&
            result.primary[i] - result.primary[i - 1] > 1) {
            const int midpoint = (result.primary[i - 1] + result.primary[i]) / 2;
            result.secondary.push_back(midpoint);
            result.secondary.push_back(midpoint + 1);
        }
    }
    return result;
}

void LDRegion::write(const LDScore::Input& input, int segmentBp, bool dominance,
                     const std::vector<std::string>& snpNames, const std::vector<double>& mu,
                     const std::vector<float>& meanRsq, const std::vector<float>& snpNum,
                     const std::vector<float>& maxRsq, const std::vector<float>& ldscore,
                     const std::string& outputPrefix) {
    const int numMarker = input.include.size();
    LOGGER << "Calculating regional mean LD score (region width =  " << segmentBp / 1000
           << "Kb with an overlap of " << segmentBp / 2000 << "Kb between regions) ... " << std::endl;

    Partitions partitions = LDRegion::partition(input, segmentBp);
    int size = 0;
    int meanSize = 0;
    int count = 0;
    for (int i = 0; i + 1 < static_cast<int>(partitions.primary.size()); i++) {
        size = partitions.primary[i + 1] - partitions.primary[i] + 1;
        if (size > 2) {
            meanSize += size;
            count++;
        }
    }
    if (count == 0) LOGGER.e(0, "no region contains at least 3 SNPs; cannot calculate regional LD score.");
    meanSize /= count;
    partitions = LDRegion::partition(input, 0, meanSize);

    std::vector<double> regional(numMarker);
    for (int i = 0; i + 1 < static_cast<int>(partitions.primary.size()); i++) {
        size = partitions.primary[i + 1] - partitions.primary[i] + 1;
        if (size < 3) continue;
        double score = 0.0;
        for (int j = partitions.primary[i]; j <= partitions.primary[i + 1]; j++) score += ldscore[j];
        score /= static_cast<double>(size);
        for (int j = partitions.primary[i]; j <= partitions.primary[i + 1]; j++) regional[j] = score;
    }
    for (int i = 0; i + 1 < static_cast<int>(partitions.secondary.size()); i++) {
        size = partitions.secondary[i + 1] - partitions.secondary[i] + 1;
        if (size < 3) continue;
        double score = 0.0;
        for (int j = partitions.secondary[i]; j <= partitions.secondary[i + 1]; j++) score += ldscore[j];
        score /= static_cast<double>(size);
        for (int j = partitions.secondary[i]; j <= partitions.secondary[i + 1]; j++) regional[j] = 0.5 * (score + regional[j]);
    }

    const std::string filename = outputPrefix + (dominance ? ".d.score.ld" : ".score.ld");
    LOGGER << "Writing the regional LD score to file [" + filename + "] ..." << std::endl;
    std::ofstream output(filename.data());
    output << "SNP chr bp freq mean_rsq snp_num max_rsq ldscore_SNP ldscore_region" << std::endl;
    for (int i = 0; i < numMarker; i++) {
        output << snpNames[input.include[i]] << " " << input.chromosomes[input.include[i]] << " "
               << input.positions[input.include[i]] << " " << 0.5 * mu[input.include[i]];
        output << " " << meanRsq[i] << " " << snpNum[i] << " " << maxRsq[i] << " " << ldscore[i] << " " << regional[i] << "\n";
    }
}
