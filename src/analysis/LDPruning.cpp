#include "infra/cpu.h"

#include "analysis/LDPruning.h"

#include "infra/Logger.h"

#include <algorithm>
#include <fstream>
#include <functional>
#include <map>
#include <ostream>
#include <string>
#include <vector>

std::vector<int> LDPruning::correlatedMarkers(int size, int start, const float* rsq, double cutoff) {
    int scratch_value = 0;
    std::vector<int> first;
    std::vector<int> second;
    for (int i = 0; i < size; i++) {
        for (int j = 0; j < i; j++) {
            if (rsq[i * size + j] > cutoff) {
                first.push_back(i + start);
                second.push_back(j + start);
            }
        }
    }

    std::vector<int> uniqueIds(first);
    uniqueIds.insert(uniqueIds.end(), second.begin(), second.end());
    std::stable_sort(uniqueIds.begin(), uniqueIds.end());
    uniqueIds.erase(std::unique(uniqueIds.begin(), uniqueIds.end()), uniqueIds.end());
    std::map<int, int> counts;
    for (int i = 0; i < static_cast<int>(uniqueIds.size()); i++) {
        scratch_value = std::count(first.begin(), first.end(), uniqueIds[i]) +
                        std::count(second.begin(), second.end(), uniqueIds[i]);
        counts.insert({uniqueIds[i], scratch_value});
    }

    #pragma omp parallel for
    for (int i = 0; i < static_cast<int>(first.size()); i++) {
        const auto firstCount = counts.find(first[i]);
        const auto secondCount = counts.find(second[i]);
        if (firstCount->second < secondCount->second) {
            scratch_value = first[i];
            first[i] = second[i];
            second[i] = scratch_value;
        }
    }
    std::stable_sort(first.begin(), first.end());
    first.erase(std::unique(first.begin(), first.end()), first.end());
    return first;
}

void LDPruning::pruneBlocks(const float* genotypes, int sampleCount, int markerCount,
                            const std::vector<int>& points, const std::vector<int>& include,
                            const std::vector<int>& chromosomes, double cutoff,
                            std::vector<int>& removed) {
    const unsigned long numIndi = sampleCount;
    const unsigned long numMarker = markerCount;
    for (unsigned long i = 0; i < points.size() - 1; i++) {
        if (chromosomes[include[points[i]]] != chromosomes[include[points[i + 1]]]) continue;
        const unsigned long size = points[i + 1] - points[i] + 1;
        if (size < 3) continue;

        float* block = new float[numIndi * size];
        #pragma omp parallel for
        for (unsigned long j = 0; j < numIndi; j++) {
            for (unsigned long k = 0, l = points[i]; k < size; k++, l++) block[j * size + k] = genotypes[j * numMarker + l];
        }

        float* rsq = new float[size * size];
        cblas_sgemm(CblasRowMajor, CblasTrans, CblasNoTrans, size, size, numIndi, 1.0, block, size, block, size, 0.0, rsq, size);
        #pragma omp parallel for
        for (unsigned long j = 0; j < size; j++) {
            for (unsigned long k = 0; k < size; k++) {
                const unsigned long index = j * size + k;
                rsq[index] /= static_cast<float>(numIndi);
                rsq[index] = rsq[index] * rsq[index];
            }
        }
        const std::vector<int> blockRemoved = correlatedMarkers(static_cast<int>(size), points[i], rsq, cutoff);
        removed.insert(removed.end(), blockRemoved.begin(), blockRemoved.end());

        delete[] block;
        delete[] rsq;
    }
}

void LDPruning::runLegacy(const float* genotypes, int sampleCount, int markerCount,
                          const std::vector<int>& primaryPoints,
                          const std::vector<int>& secondaryPoints,
                          const std::vector<int>& include,
                          const std::vector<int>& chromosomes, double cutoff,
                          const std::vector<std::string>& markerNames,
                          std::vector<int>& retained,
                          const std::string& outputPrefix,
                          const std::function<void(const std::vector<std::string>&)>& removeCallback) {
    const std::vector<int> originalInclude(include);

    LOGGER << "\nPruning SNPs for LD ..." << std::endl;
    std::vector<int> removed;
    pruneBlocks(genotypes, sampleCount, markerCount, primaryPoints, originalInclude,
                chromosomes, cutoff, removed);
    if (secondaryPoints.size() > 1) {
        pruneBlocks(genotypes, sampleCount, markerCount, secondaryPoints, originalInclude,
                    chromosomes, cutoff, removed);
    }

    std::stable_sort(removed.begin(), removed.end());
    removed.erase(std::unique(removed.begin(), removed.end()), removed.end());

    std::vector<std::string> removedNames(removed.size());
    const unsigned long removedCount = removed.size();
    #pragma omp parallel for
    for (unsigned long i = 0; i < removedCount; i++) {
        removedNames[i] = markerNames[originalInclude[removed[i]]];
    }
    removeCallback(removedNames);

    const unsigned long remaining = retained.size();
    LOGGER << "After LD-pruning, " << remaining << " SNPs remain." << std::endl;

    const std::string prunedFile = outputPrefix + ".prune.in";
    std::ofstream output(prunedFile.c_str());
    for (unsigned long i = 0; i < remaining; i++) output << markerNames[retained[i]] << std::endl;
    output << std::endl;

    LOGGER << "The list of " << remaining << " LD-pruned SNPs (pruned in) has been saved in the file [" + prunedFile + "]." << std::endl;
}
