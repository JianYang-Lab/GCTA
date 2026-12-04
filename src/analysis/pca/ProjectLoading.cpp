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
T parse_value(const std::string& value);

template <>
float parse_value<float>(const std::string& value) {
    return std::atof(value.c_str());
}

template <>
double parse_value<double>(const std::string& value) {
    return std::stod(value);
}

std::vector<int> match_names(const std::vector<std::string>& requested,
                             const std::vector<std::string>& available) {
    std::map<std::string, int> positions;
    const int num_available = static_cast<int>(available.size());
    for (int i = 0; i < num_available; i++) positions.insert({available[i], i});
    std::vector<int> matches;
    matches.reserve(requested.size());
    for (const auto& name : requested) {
        const auto found = positions.find(name);
        matches.push_back(found == positions.end() ? -9 : found->second);
    }
    return matches;
}

bool equal_ignore_case(const std::string& first, const std::string& second) {
    if (first.length() != second.length()) return false;
    return std::equal(second.begin(), second.end(), first.begin(), [](unsigned char left, unsigned char right) {
        return std::tolower(left) == std::tolower(right);
    });
}

} // namespace

template <typename T>
void project_loading::project(const std::string& loading_prefix, const std::string& output_prefix,
                              int output_count, const Input& input) {
    const std::string loading_file = loading_prefix + ".pcl";
    std::ifstream loading(loading_file);
    if (!loading) LOGGER.e(0, "cannot open the loading file [" + loading_file + "] to read.");

    const std::string output_file = output_prefix + ".proj.eigenvec";
    std::ofstream output(output_file);
    if (!output) LOGGER.e(0, "failed to open the file [" + output_file + "] to write.");

    LOGGER << "Reading PC loadings of SNPs from [" + loading_file + "]." << std::endl;
    std::string value;
    std::vector<std::string> values;
    std::string header;
    std::getline(loading, header);
    const size_t loading_count = std::count(header.begin(), header.end(), 'p');
    LOGGER << "Number of PC loading vectors: " << loading_count << std::endl;
    while (loading >> value) values.push_back(value);
    loading.close();

    const int column_count = loading_count + 4;
    const int snp_count = values.size() / column_count;
    LOGGER << "Number of SNPs in loading array: " << snp_count << "." << std::endl;
    if (values.size() % column_count != 0) LOGGER.e(0, "invalid number of columns in the PC loading file. Please check.");
    if (output_count > static_cast<int>(loading_count)) {
        LOGGER.e(0, "only " + std::to_string(loading_count) + " vectors of PC loadings available, thus not able to project onto " + std::to_string(output_count) + " PCs.");
    }

    std::vector<std::string> snps(snp_count);
    std::vector<std::string> allele1(snp_count);
    std::vector<std::string> allele2(snp_count);
    std::vector<T> mu(snp_count);
    std::vector<T> loadings(snp_count * output_count);
    for (int snp = 0; snp < snp_count; snp++) {
        const int base = snp * column_count;
        snps[snp] = values[base];
        allele1[snp] = values[base + 1];
        allele2[snp] = values[base + 2];
        mu[snp] = parse_value<T>(values[base + 3]);
        for (int pc = 0; pc < output_count; pc++) {
            loadings[snp * output_count + pc] = parse_value<T>(values[base + 4 + pc]);
        }
    }
    values.clear();
    values.shrink_to_fit();

    LOGGER << "Matching alleles..." << std::endl;
    const std::vector<int> indices = match_names(snps, input.snp_names_);
    const std::unordered_set<int> original(input.include_.begin(), input.include_.end());
    input.include_.clear();

    std::vector<T> filtered;
    filtered.reserve(snp_count * output_count);
    LOGGER << "Adjusting A1" << std::endl;
    std::vector<std::string> missing;
    std::vector<T> adjusted_mu;
    for (int snp = 0; snp < snp_count; snp++) {
        const int current = indices[snp];
        if (current >= 0 && original.find(current) != original.end()) {
            if ((equal_ignore_case(allele1[snp], input.first_alleles_[current]) &&
                 equal_ignore_case(allele2[snp], input.second_alleles_[current])) ||
                (equal_ignore_case(allele1[snp], input.second_alleles_[current]) &&
                 equal_ignore_case(allele2[snp], input.first_alleles_[current]))) {
                input.include_.push_back(current);
                adjusted_mu.push_back(mu[snp]);
                input.reference_alleles_[current] = allele1[snp];
                filtered.insert(filtered.end(), loadings.begin() + output_count * snp,
                                loadings.begin() + output_count * snp + output_count);
                continue;
            }
        }
        missing.push_back(snps[snp]);
    }
    loadings.clear();
    loadings.shrink_to_fit();

    const Eigen::Map<Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> loading_matrix(
        filtered.data(), input.include_.size(), output_count);
    LOGGER << " " << loading_matrix.rows() << " SNPs are included for loading" << std::endl;
    if (!missing.empty()) {
        LOGGER.w(0, std::to_string(missing.size()) + " SNPs are not found or alleles mismatch in the target genotype");
        const std::string missing_file = output_prefix + ".proj.missnp";
        LOGGER << " See [" << missing_file << "] for details. If there are many missing SNPs, the projection might be biased." << std::endl;
        std::ofstream missing_output(missing_file);
        std::ostream_iterator<std::string> iterator(missing_output, "\n");
        std::copy(missing.begin(), missing.end(), iterator);
    }
    missing.clear();
    missing.shrink_to_fit();

    LOGGER << "Standardizing genotypes and projecting PCs..." << std::endl;
    LOGGER << "Total number of subjects: " << input.keep_.size() << "\n"
           << std::endl;
    LOGGER << "Processing subject number: " << std::endl;
    Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> pcs(input.keep_.size(), output_count);
    #pragma omp parallel for ordered schedule(dynamic)
    for (std::size_t i = 0; i < input.keep_.size(); i++) {
        LOGGER << std::to_string(i + 1) + "\r" << std::flush;
        Eigen::Matrix<T, 1, Eigen::Dynamic> genotypes(input.include_.size());
        for (std::size_t j = 0; j < input.include_.size(); j++) {
            const int marker = input.include_[j];
            const int sample = input.keep_[i];
            if (!input.snp1_[marker][sample] || input.snp2_[marker][sample]) {
                genotypes(j) = input.snp1_[marker][sample] + input.snp2_[marker][sample];
                if (input.first_alleles_[marker] != input.reference_alleles_[marker]) genotypes(j) = 2.0 - genotypes(j);
                genotypes(j) = (genotypes(j) - adjusted_mu[j]) /
                               std::sqrt(adjusted_mu[j] * (1.0 - 0.5 * adjusted_mu[j]));
            } else {
                genotypes(j) = 0.0;
            }
        }
        pcs.row(i) = genotypes * loading_matrix;
        genotypes.resize(0);
    }

    for (std::size_t i = 0; i < input.keep_.size(); i++) {
        output << input.family_ids_[input.keep_[i]] << "\t" << input.individual_ids_[input.keep_[i]] << "\t";
        for (int pc = 0; pc < output_count; pc++) output << pcs(i, pc) << "\t";
        output << "\n";
    }
    output.close();
    LOGGER << "\nFinished, and the PCs have all been saved to " << output_file << std::endl;
}

template void project_loading::project<float>(const std::string&, const std::string&, int, const Input&);
template void project_loading::project<double>(const std::string&, const std::string&, int, const Input&);
