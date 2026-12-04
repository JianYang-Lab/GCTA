#include "analysis/eqtl/ExpressionData.h"

#include "infra/Logger.h"

#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

ExpressionData::ExpressionData(const std::string& filename) {
    std::ifstream input(filename);
    if (!input.is_open()) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
    LOGGER << "Reading gene expression / methylation data from [" + filename + "] ..." << std::endl;

    std::string line;
    std::getline(input, line);
    std::stringstream header(line);
    std::string name;
    if (!(header >> name)) LOGGER.e(0, "there needs to be at least 3 columns in the file [" + filename + "].");
    if (!(header >> name)) LOGGER.e(0, "there needs to be at least 3 columns in the file [" + filename + "].");
    std::map<std::string, int> probe_map;
    while (header >> name) {
        probe_map.insert(std::make_pair(name, static_cast<int>(probe_names_.size())));
        if (probe_map.size() != probe_names_.size() + 1) {
            LOGGER.e(0, "duplicated probe names found: \"" + name + "\".");
        }
        probe_names_.push_back(name);
    }
    if (probe_names_.empty()) LOGGER.e(0, "there needs to be at least 3 columns in the file [" + filename + "].");

    std::vector<std::vector<double>> rows;
    std::vector<std::vector<bool>> row_valid;
    std::map<std::string, int> sample_map;
    int line_number = 1;
    while (std::getline(input, line)) {
        line_number++;
        std::stringstream stream(line);
        std::string family_id, individual_id, value;
        if (!(stream >> family_id)) LOGGER.e(0, "in line " + std::to_string(line_number) + ".");
        if (!(stream >> individual_id)) LOGGER.e(0, "in line " + std::to_string(line_number) + ".");
        fid_.push_back(family_id);
        pid_.push_back(individual_id);
        std::string sample_id = family_id + ":" + individual_id;
        sample_map.insert(std::make_pair(sample_id, static_cast<int>(fid_.size() - 1)));
        if (sample_map.size() != fid_.size()) {
            LOGGER.e(0, "Duplicate individual ID found: \"" + family_id + "\t" + individual_id + "\".");
        }

        std::vector<double> row(probe_names_.size());
        std::vector<bool> valid(probe_names_.size());
        for (size_t column = 0; column < probe_names_.size(); column++) {
            if (!(stream >> value)) LOGGER.e(0, "in line " + std::to_string(line_number) + ".");
            valid[column] = value != "-9";
            row[column] = valid[column] ? atof(value.c_str()) : 1e10;
        }
        rows.push_back(row);
        row_valid.push_back(valid);
    }

    probe_data_.resize(rows.size(), probe_names_.size());
    valid_data_ = row_valid;
    for (size_t row = 0; row < rows.size(); row++) {
        for (size_t column = 0; column < probe_names_.size(); column++) {
            probe_data_(row, column) = rows[row][column];
        }
    }
    LOGGER << "Expression data for " << probe_names_.size() << " probes of " << rows.size()
           << " individuals have been included from the file [" + filename + "]." << std::endl;
}
