#include "analysis/population/GeneticDistance.h"

#include "data/individual/formats/BimFile.h"

#include "infra/Logger.h"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

int split_hap_map_fields(const std::string& text, std::vector<std::string>& fields) {
    if (text.empty()) return 0;
    fields.clear();

    const std::string separator = " ,\t;\n";
    bool looking = false;
    std::string field;
    std::string symbol_pool = "`1234567890-=~!@#$%^&*()_+qwertyuiop[]\\asdfghjkl;'zxcvbnm,./QWERTYUIOP{}|ASDFGHJKL:\"ZXCVBNM<>? \t\n";
    for (char value : separator) {
        const auto position = symbol_pool.find(value);
        if (position != std::string::npos) symbol_pool.erase(symbol_pool.begin() + position);
    }
    for (char value : text) {
        if (symbol_pool.find(value) != std::string::npos) {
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

} // namespace

std::vector<genetic_distance::Marker> genetic_distance::read_plink_bim(const std::string& bim_file) {
    std::ifstream input(bim_file.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + bim_file + "] to read.");
    LOGGER << "Reading PLINK BIM file from [" + bim_file + "]." << std::endl;

    // The shared reader stops at a non-numeric chromosome instead of
    // appending a stale record and dropping the rest of the file.
    const bim_file::Records records = bim_file::read_token_bim(input, bim_file);
    input.close();

    std::vector<Marker> markers;
    markers.reserve(records.chromosomes_.size());
    for (std::size_t i = 0; i < records.chromosomes_.size(); i++) {
        markers.push_back({records.chromosomes_[i], records.snp_names_[i], records.positions_[i],
                           records.allele1_[i], records.allele2_[i]});
    }
    LOGGER << markers.size() << " SNPs to be included from [" + bim_file + "]." << std::endl;

    std::map<std::string, int> name_map;
    for (std::size_t i = 0; i < markers.size(); i++) {
        if (name_map.find(markers[i].name_) != name_map.end()) {
            LOGGER << "Warning: Duplicated SNP ID \"" + markers[i].name_ + "\" ";
            std::stringstream renamed;
            renamed << markers[i].name_ << "_" << i + 1;
            markers[i].name_ = renamed.str();
            LOGGER << "has been changed to \"" + markers[i].name_ + "\"\n.";
        }
        name_map.insert(std::pair<std::string, int>(markers[i].name_, i));
    }
    return markers;
}

void genetic_distance::write_hap_map(const std::string& map_prefix, int autosome_count,
                                     const std::vector<Marker>& markers,
                                     const std::string& output_prefix) {
    std::vector<std::vector<std::vector<double>>> hap_map(autosome_count);
    for (int i = 0; i < autosome_count; i++) {
        std::stringstream filename;
        filename << map_prefix << i + 1 << "_CEU_b36.txt";
        std::ifstream input(filename.str());
        if (!input) LOGGER.e(0, "cannot open the HAPMAP genetic map file " + filename.str() + ".");

        hap_map[i].resize(2);
        std::string line;
        std::vector<std::string> fields;
        std::getline(input, line);
        while (std::getline(input, line)) {
            if (split_hap_map_fields(line, fields) < 3) continue;
            hap_map[i][0].push_back(std::atof(fields[0].c_str()));
            hap_map[i][1].push_back(std::atof(fields[1].c_str()));
        }
    }

    std::vector<double> distances(markers.size());
    const int num_markers = static_cast<int>(markers.size());
    for (int i = 0; i < num_markers; i++) {
        if (i == 0 || markers[i - 1].chromosome_ != markers[i].chromosome_) {
            distances[i] = 0.0;
            continue;
        }
        const int chromosome = markers[i].chromosome_ - 1;
        if (chromosome < 0 || chromosome >= autosome_count) {
            // The map prefix has one file per autosome; anything else would
            // index outside hap_map.
            LOGGER.e(0, "no HAPMAP genetic map for chromosome " + std::to_string(markers[i].chromosome_) +
                            ": the map prefix covers chromosomes 1 to " +
                            std::to_string(autosome_count) + ".");
        }
        auto first = std::upper_bound(hap_map[chromosome][0].begin(), hap_map[chromosome][0].end(),
                                      markers[i - 1].position_);
        auto second = std::upper_bound(hap_map[chromosome][0].begin(), hap_map[chromosome][0].end(),
                                       markers[i].position_);
        if (first == hap_map[chromosome][0].end() || second == hap_map[chromosome][0].end()) {
            distances[i] = markers[i].position_ - markers[i - 1].position_;
            continue;
        }

        // A marker before the first map entry has no interval of its own;
        // it takes the rate of the first one instead of reading before it.
        int first_position = first - hap_map[chromosome][0].begin();
        const int second_position = second - hap_map[chromosome][0].begin();
        double previous = markers[i - 1].position_;
        while (first_position < second_position) {
            distances[i] += (hap_map[chromosome][0][first_position] - previous) *
                            hap_map[chromosome][1][std::max(first_position - 1, 0)];
            previous = hap_map[chromosome][0][first_position];
            first_position++;
        }
        distances[i] +=
            (markers[i].position_ - previous) * hap_map[chromosome][1][std::max(first_position - 1, 0)];
    }

    const std::string output_file = output_prefix + ".genetdst";
    std::ofstream output(output_file);
    if (!output) LOGGER.e(0, "cannot open file " + output_file + " to write.");
    for (std::size_t i = 0; i < markers.size(); i++) {
        output << markers[i].chromosome_ << "\t" << markers[i].name_ << "\t"
               << distances[i] * 1e-6 << "\t" << markers[i].position_ << "\t"
               << markers[i].allele1_ << "\t" << markers[i].allele2_ << std::endl;
    }
    output.close();
    LOGGER << "Genetic distances have been created, and been saved in [" + output_file + "]." << std::endl;
}
