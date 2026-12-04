#include "data/individual/formats/DosageMap.h"

#include "data/individual/formats/IdList.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <istream>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

const char* const k_read_error =
    "Reading dosage data failed. Please check the format of the map file.";

void read_header(std::istream& input, bool allow_rsq_hat) {
    std::string line;
    std::getline(input, line);

    std::vector<std::string> fields;
    const int column_count = split_fields(line, fields, " \t\n");
    if (column_count < 7) LOGGER.e(0, k_read_error);
    if (fields[6] != "Rsq" && !(allow_rsq_hat && fields[6] == "Rsq_hat")) LOGGER.e(0, k_read_error);
}

bool parse_line(const std::string& line, dosage_map::Mach& map) {
    std::istringstream stream(line);
    const std::string error_string = std::string(k_read_error) + "\nError occurs in line: " + stream.str();

    std::string token;
    if (!(stream >> token)) return false;
    map.snp_names_.push_back(token);

    if (!(stream >> token)) LOGGER.e(0, error_string);
    map.first_alleles_.push_back(token);
    if (!(stream >> token)) LOGGER.e(0, error_string);
    map.second_alleles_.push_back(token);

    double value = 0.0;
    for (int i = 0; i < 4; i++) {
        if (!(stream >> value)) LOGGER.e(0, error_string);
    }
    map.rsq_.push_back(value);
    return true;
}

} // namespace

dosage_map::Mach dosage_map::read_mach(std::istream& input, const std::string& filename) {
    (void)filename;
    Mach map;
    read_header(input, true);

    std::string line;
    while (std::getline(input, line)) {
        if (!parse_line(line, map)) break;
    }
    return map;
}

dosage_map::Mach dosage_map::read_mach_gz(std::istream& input, const std::string& filename) {
    (void)filename;
    Mach map;
    read_header(input, false);

    std::string line;
    while (true) {
        std::getline(input, line);
        if (input.fail() || !input.good()) break;
        if (!parse_line(line, map)) break;
        if (input.fail() || !input.good()) break;
    }
    return map;
}

namespace {
std::map<std::string, int> read_id_map(const std::string& filename, bool& enabled) {
    std::map<std::string, int> ids;
    if (filename.empty()) return ids;
    enabled = true;
    std::ifstream input(filename.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    const std::vector<std::string> pairs = id_list::read_individual_list(input);
    for (size_t index = 0; index < pairs.size(); index++) {
        ids.insert(std::make_pair(pairs[index], static_cast<int>(index)));
    }
    return ids;
}
} // namespace

dosage_map::MachFilter dosage_map::read_mach_filter(const std::string& keep_file,
                                                    const std::string& remove_file,
                                                    const std::string& blup_file) {
    MachFilter filter;
    filter.keep_ = read_id_map(keep_file, filter.keep_enabled_);
    filter.blup_ = read_id_map(blup_file, filter.blup_enabled_);
    filter.remove_ = read_id_map(remove_file, filter.remove_enabled_);
    return filter;
}

dosage_map::MachIndividuals dosage_map::read_mach_individuals(std::istream& input, const MachFilter& filter) {
    MachIndividuals individuals;
    std::string line_text, str_buf, id_buf;
    std::vector<std::string> vs_buf;
    while (std::getline(input, line_text)) {
        bool kp_flag = true;
        std::stringstream ss(line_text);
        if (!(ss >> str_buf)) break;
        const int separator_pos = split_fields(str_buf, vs_buf, ">");
        if (separator_pos > 1) {
            if (vs_buf[0].empty()) LOGGER.e(0, "the family ID of the individual [" + str_buf + "] is missing.");
            else vs_buf[0].erase(vs_buf[0].end() - 1);
        } else if (separator_pos == 1) {
            vs_buf.push_back(vs_buf[0]);
        } else {
            break;
        }
        id_buf = vs_buf[0] + ":" + vs_buf[1];
        if (filter.keep_enabled_ && filter.keep_.find(id_buf) == filter.keep_.end()) kp_flag = false;
        if (kp_flag && filter.blup_enabled_ && filter.blup_.find(id_buf) == filter.blup_.end()) kp_flag = false;
        if (kp_flag && filter.remove_enabled_ && filter.remove_.find(id_buf) != filter.remove_.end()) kp_flag = false;
        if (kp_flag) {
            individuals.selected_.push_back(1);
            individuals.family_ids_.push_back(vs_buf[0]);
            individuals.individual_ids_.push_back(vs_buf[1]);
            individuals.ids_.push_back(id_buf);
        } else {
            individuals.selected_.push_back(0);
        }
    }
    return individuals;
}

dosage_map::MachDosage dosage_map::read_mach_dosage(std::istream& input, int snp_count,
                                                    const std::vector<int>& snp_mask, int retained_snp_count,
                                                    const std::vector<int>& selected) {
    MachDosage dosage;
    dosage.values_.assign(std::count(selected.begin(), selected.end(), 1),
                          std::vector<float>(retained_snp_count));
    std::string line_text, str_buf;
    int k = 0;
    for (int selected_flag : selected) {
        std::getline(input, line_text);
        if (selected_flag == 0) continue;
        std::stringstream ss(line_text);
        if (!(ss >> str_buf)) break;
        if (!(ss >> str_buf)) break;
        int j = 0;
        for (int i = 0; i < snp_count; i++) {
            ss >> str_buf;
            double dosage_value = std::atof(str_buf.c_str());
            if (str_buf == "X" || str_buf == "NA") {
                if (!dosage.missing_) {
                    LOGGER << "Warning: missing values detected in the dosage data." << std::endl;
                    dosage.missing_ = true;
                }
                dosage_value = 1e6;
            }
            if (snp_mask[i]) dosage.values_[k][j++] = dosage_value;
        }
        k++;
    }
    return dosage;
}

dosage_map::Beagle dosage_map::read_beagle(std::istream& input, const std::string& filename) {
    Beagle map;
    const std::string error_prefix =
        "Reading SNP summary information filed? Please check the format of [" + filename + "].";
    char line_buffer[1000];

    input.getline(line_buffer, sizeof(line_buffer), '\n'); // skip the header
    while (true) {
        input.getline(line_buffer, sizeof(line_buffer), '\n');
        if (input.fail() || !input.good()) break;

        std::istringstream stream(line_buffer);
        const std::string error_string = error_prefix + "\nError line: " + stream.str();

        int value = 0;
        if (!(stream >> value)) LOGGER.e(0, error_string);
        map.chromosomes_.push_back(value);
        std::string token;
        if (!(stream >> token)) LOGGER.e(0, error_string);
        map.snp_names_.push_back(token);
        if (!(stream >> value)) LOGGER.e(0, error_string);
        map.positions_.push_back(value);
        if (!(stream >> token)) LOGGER.e(0, error_string);
        map.first_alleles_.push_back(token);
        if (!(stream >> token)) LOGGER.e(0, error_string);
        map.second_alleles_.push_back(token);
        for (int i = 0; i < 3; i++) {
            if (!(stream >> token)) LOGGER.e(0, error_string);
        }

        double rsq = 0.0;
        for (int i = 0; i < 3; i++) {
            if (!(stream >> rsq)) LOGGER.e(0, error_string);
        }
        map.rsq_.push_back(rsq);
        for (int i = 0; i < 2; i++) {
            if (!(stream >> rsq)) LOGGER.e(0, error_string);
        }
        if (stream >> rsq) LOGGER.e(0, error_string);
    }
    return map;
}

namespace {
constexpr int K_DOSAGE_LINE_LENGTH = 10000000;
}

std::vector<std::string> dosage_map::read_beagle_samples(std::istream& input) {
    std::vector<char> line_buffer(K_DOSAGE_LINE_LENGTH);
    input.getline(line_buffer.data(), K_DOSAGE_LINE_LENGTH, '\n');
    std::stringstream ss(line_buffer.data());
    std::string str_buf;
    for (int i = 0; i < 3; i++) ss >> str_buf;
    std::vector<std::string> ids;
    while (ss >> str_buf) ids.push_back(str_buf);
    return ids;
}

std::vector<std::vector<float>> dosage_map::read_beagle_dosage(
    std::istream& input, const std::vector<std::string>& snp_names,
    const std::vector<int>& snp_mask, const std::vector<int>& individual_mask,
    int retained_snp_count, int retained_individual_count) {
    std::vector<char> line_buffer(K_DOSAGE_LINE_LENGTH);
    std::vector<std::vector<float>> values(retained_individual_count,
                                           std::vector<float>(retained_snp_count));
    std::string str_buf;
    const int individual_count = individual_mask.size();
    int line = 0, individual_index = 0;
    double dosage_value = 0.0;
    while (true) {
        input.getline(line_buffer.data(), K_DOSAGE_LINE_LENGTH, '\n');
        if (input.fail() || !input.good()) break;
        if (!snp_mask[line++]) continue;
        std::stringstream ss(line_buffer.data());
        ss >> str_buf;
        if (str_buf != snp_names[line - 1]) {
            std::stringstream errmsg;
            errmsg << "the " << line << " th SNP [" + snp_names[line - 1] + "] in the summary file doesn't match to that in the dosage file." << std::endl;
            LOGGER.e(0, errmsg.str());
        }
        ss >> str_buf >> str_buf;
        int j = 0;
        for (int i = 0; i < individual_count; i++) {
            ss >> dosage_value;
            if (individual_mask[i]) values[j++][individual_index] = dosage_value;
        }
        individual_index++;
    }
    return values;
}

dosage_map::RsqUpdate dosage_map::read_rsq(
    std::istream& input,
    const std::map<std::string, int>& snp_name_map,
    int snp_count) {
    RsqUpdate update;
    update.values_.resize(snp_count, 0.0);
    std::string name;
    while (input) {
        input >> name;
        if (input.eof()) break;
        const auto found = snp_name_map.find(name);
        std::string value;
        input >> value;
        const double rsq = std::atof(value.c_str());
        if (found != snp_name_map.end()) {
            if (rsq > 2.0 || rsq < 0.0)
                LOGGER.e(0, "invalid value of imputation Rsq for the SNP " + name + ".");
            update.values_[found->second] = rsq;
            update.updated_++;
        }
        std::getline(input, value);
    }
    return update;
}

dosage_map::RsqFilter dosage_map::filter_rsq(
    const std::map<std::string, int>& snp_name_map,
    const std::vector<double>& imp_rsq,
    double cutoff) {
    RsqFilter filter;
    std::map<std::string, int>::const_iterator iter, end = snp_name_map.end();
    for (iter = snp_name_map.begin(); iter != end; iter++) {
        if (imp_rsq[iter->second] < cutoff) continue;
        filter.snp_name_map_.insert(*iter);
        filter.include_.push_back(iter->second);
    }
    if (filter.include_.empty()) LOGGER.e(0, "no SNP is retained for analysis.");
    std::stable_sort(filter.include_.begin(), filter.include_.end());
    return filter;
}
