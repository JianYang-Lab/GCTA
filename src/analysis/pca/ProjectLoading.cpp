#include "infra/numeric_backend.h"

#include "analysis/pca/ProjectLoading.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <map>
#include <ostream>
#include <string>
#include <unordered_set>
#include <vector>

namespace {

template <typename T>
T parseValue(const std::string& value);

template <>
float parseValue<float>(const std::string& value) {
    return std::atof(value.c_str());
}

template <>
double parseValue<double>(const std::string& value) {
    return std::stod(value);
}

std::vector<int> matchNames(const std::vector<std::string>& requested,
                            const std::vector<std::string>& available) {
    std::map<std::string, int> positions;
    const int numAvailable = static_cast<int>(available.size());
    for (int i = 0; i < numAvailable; i++) positions.insert({available[i], i});
    std::vector<int> matches;
    matches.reserve(requested.size());
    for (const auto& name : requested) {
        const auto found = positions.find(name);
        matches.push_back(found == positions.end() ? -9 : found->second);
    }
    return matches;
}

bool equalIgnoreCase(const std::string& first, const std::string& second) {
    if (first.length() != second.length()) return false;
    return std::equal(second.begin(), second.end(), first.begin(), [](unsigned char left, unsigned char right) {
        return std::tolower(left) == std::tolower(right);
    });
}

} // namespace

template <typename T>
void ProjectLoading::project(const std::string& loadingPrefix, const std::string& outputPrefix,
                             int outputCount, const Input& input) {
    const std::string loadingFile = loadingPrefix + ".pcl";
    std::ifstream loading(loadingFile);
    if (!loading) LOGGER.e(0, "cannot open the loading file [" + loadingFile + "] to read.");

    const std::string outputFile = outputPrefix + ".proj.eigenvec";
    std::ofstream output(outputFile);
    if (!output) LOGGER.e(0, "failed to open the file [" + outputFile + "] to write.");

    LOGGER << "Reading PC loadings of SNPs from [" + loadingFile + "]." << std::endl;
    std::string value;
    std::vector<std::string> values;
    std::string header;
    std::getline(loading, header);
    const size_t loadingCount = std::count(header.begin(), header.end(), 'p');
    LOGGER << "Number of PC loading vectors: " << loadingCount << std::endl;
    while (loading >> value) values.push_back(value);
    loading.close();

    const int columnCount = loadingCount + 4;
    const int snpCount = values.size() / columnCount;
    LOGGER << "Number of SNPs in loading array: " << snpCount << "." << std::endl;
    if (values.size() % columnCount != 0) LOGGER.e(0, "invalid number of columns in the PC loading file. Please check.");
    if (outputCount > static_cast<int>(loadingCount)) {
        LOGGER.e(0, "only " + std::to_string(loadingCount) + " vectors of PC loadings available, thus not able to project onto " + std::to_string(outputCount) + " PCs.");
    }

    std::vector<std::string> snps(snpCount);
    std::vector<std::string> allele1(snpCount);
    std::vector<std::string> allele2(snpCount);
    std::vector<T> mu(snpCount);
    std::vector<T> loadings(snpCount * outputCount);
    for (int snp = 0; snp < snpCount; snp++) {
        const int base = snp * columnCount;
        snps[snp] = values[base];
        allele1[snp] = values[base + 1];
        allele2[snp] = values[base + 2];
        mu[snp] = parseValue<T>(values[base + 3]);
        for (int pc = 0; pc < outputCount; pc++) {
            loadings[snp * outputCount + pc] = parseValue<T>(values[base + 4 + pc]);
        }
    }
    values.clear();
    values.shrink_to_fit();

    LOGGER << "Matching alleles..." << std::endl;
    const std::vector<int> indices = matchNames(snps, input.snpNames);
    const std::unordered_set<int> original(input.include.begin(), input.include.end());
    input.include.clear();

    std::vector<T> filtered;
    filtered.reserve(snpCount * outputCount);
    LOGGER << "Adjusting A1" << std::endl;
    std::vector<std::string> missing;
    std::vector<T> adjustedMu;
    for (int snp = 0; snp < snpCount; snp++) {
        const int current = indices[snp];
        if (current >= 0 && original.find(current) != original.end()) {
            if ((equalIgnoreCase(allele1[snp], input.firstAlleles[current]) &&
                 equalIgnoreCase(allele2[snp], input.secondAlleles[current])) ||
                (equalIgnoreCase(allele1[snp], input.secondAlleles[current]) &&
                 equalIgnoreCase(allele2[snp], input.firstAlleles[current]))) {
                input.include.push_back(current);
                adjustedMu.push_back(mu[snp]);
                input.referenceAlleles[current] = allele1[snp];
                filtered.insert(filtered.end(), loadings.begin() + outputCount * snp,
                                loadings.begin() + outputCount * snp + outputCount);
                continue;
            }
        }
        missing.push_back(snps[snp]);
    }
    loadings.clear();
    loadings.shrink_to_fit();

    const Eigen::Map<Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> loadingMatrix(
        filtered.data(), input.include.size(), outputCount);
    LOGGER << " " << loadingMatrix.rows() << " SNPs are included for loading" << std::endl;
    if (!missing.empty()) {
        LOGGER.w(0, std::to_string(missing.size()) + " SNPs are not found or alleles mismatch in the target genotype");
        const std::string missingFile = outputPrefix + ".proj.missnp";
        LOGGER << " See [" << missingFile << "] for details. If there are many missing SNPs, the projection might be biased." << std::endl;
        std::ofstream missingOutput(missingFile);
        std::ostream_iterator<std::string> iterator(missingOutput, "\n");
        std::copy(missing.begin(), missing.end(), iterator);
    }
    missing.clear();
    missing.shrink_to_fit();

    LOGGER << "Standardizing genotypes and projecting PCs..." << std::endl;
    LOGGER << "Total number of subjects: " << input.keep.size() << "\n"
           << std::endl;
    LOGGER << "Processing subject number: " << std::endl;
    Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> pcs(input.keep.size(), outputCount);
    #pragma omp parallel for ordered schedule(dynamic)
    for (std::size_t i = 0; i < input.keep.size(); i++) {
        LOGGER << std::to_string(i + 1) + "\r" << std::flush;
        Eigen::Matrix<T, 1, Eigen::Dynamic> genotypes(input.include.size());
        for (std::size_t j = 0; j < input.include.size(); j++) {
            const int marker = input.include[j];
            const int sample = input.keep[i];
            if (!input.snp1[marker][sample] || input.snp2[marker][sample]) {
                genotypes(j) = input.snp1[marker][sample] + input.snp2[marker][sample];
                if (input.firstAlleles[marker] != input.referenceAlleles[marker]) genotypes(j) = 2.0 - genotypes(j);
                genotypes(j) = (genotypes(j) - adjustedMu[j]) /
                               std::sqrt(adjustedMu[j] * (1.0 - 0.5 * adjustedMu[j]));
            } else {
                genotypes(j) = 0.0;
            }
        }
        pcs.row(i) = genotypes * loadingMatrix;
        genotypes.resize(0);
    }

    for (std::size_t i = 0; i < input.keep.size(); i++) {
        output << input.familyIds[input.keep[i]] << "\t" << input.individualIds[input.keep[i]] << "\t";
        for (int pc = 0; pc < outputCount; pc++) output << pcs(i, pc) << "\t";
        output << "\n";
    }
    output.close();
    LOGGER << "\nFinished, and the PCs have all been saved to " << outputFile << std::endl;
}

template void ProjectLoading::project<float>(const std::string&, const std::string&, int, const Input&);
template void ProjectLoading::project<double>(const std::string&, const std::string&, int, const Input&);
