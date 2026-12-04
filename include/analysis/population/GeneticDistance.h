#pragma once

#include <string>
#include <vector>

namespace genetic_distance {
struct Marker {
    int chromosome_;
    std::string name_;
    int position_;
    std::string allele1_;
    std::string allele2_;
};

std::vector<Marker> read_plink_bim(const std::string& bim_file);

void write_hap_map(const std::string& map_prefix, int autosome_count,
                   const std::vector<Marker>& markers, const std::string& output_prefix);
} // namespace genetic_distance
