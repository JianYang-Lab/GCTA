#include "analysis/grm/GRMMerge.h"

#include "analysis/grm/DenseGRM.h"

#include "data/individual/IdMap.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <fstream>
#include <istream>
#include <ostream>
#include <set>
#include <string>
#include <utility>
#include <vector>

std::vector<std::string> grm_merge::read_file_names(std::istream& input) {
    std::vector<std::string> names;
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty()) continue;

        std::vector<std::string> fields;
        split_fields(line, fields);
        if (fields.size() == 1) names.push_back(fields[0]);
    }
    return names;
}

std::vector<std::string> grm_merge::read_file_list(const std::string& grm_list_file, bool out_log) {
    std::ifstream list_file(grm_list_file.c_str());
    if (!list_file) LOGGER.e(0, "cannot open the file [" + grm_list_file + "] to read.");
    std::vector<std::string> grm_files = read_file_names(list_file);
    if (out_log) LOGGER << "There are " << grm_files.size() << " GRM file names specified in [" + grm_list_file + "]." << std::endl;
    if (grm_files.size() > 1000) {
        LOGGER.e(0, "too many GRM file names specified in [" + grm_list_file + "]. The maximum number is 1000.");
    }
    if (grm_files.size() < 1) LOGGER.e(0, "no GRM file name is found in [" + grm_list_file + "].");
    return grm_files;
}

grm_merge::Samples grm_merge::make_sample_table(IdFile ids) {
    Samples samples;
    samples.family_ids_ = std::move(ids.family_ids_);
    samples.individual_ids_ = std::move(ids.individual_ids_);
    samples.keep_.resize(ids.ids_.size());
    for (std::size_t i = 0; i < ids.ids_.size(); i++) {
        samples.keep_[i] = static_cast<int>(i);
        samples.id_map_.emplace(ids.ids_[i], static_cast<int>(i));
    }
    return samples;
}

grm_merge::IdFile grm_merge::read_ids(const std::string& grm_file, bool out_id_log, Samples& samples) {
    const std::string grm_id_file = grm_file + ".grm.id";
    if (out_id_log) LOGGER << "Reading IDs of the GRM from [" + grm_id_file + "]." << std::endl;
    std::ifstream input(grm_id_file.c_str());
    if (!input) LOGGER.e(0, "cannot open the file [" + grm_id_file + "] to read.");
    std::string token, id;
    IdFile ids;
    while (input) {
        input >> token;
        if (input.eof()) break;
        ids.family_ids_.push_back(token);
        id = token + ":";
        input >> token;
        ids.individual_ids_.push_back(token);
        id += token;
        ids.ids_.push_back(id);
        std::getline(input, token);
    }
    input.close();
    const int count = ids.ids_.size();
    if (out_id_log) LOGGER << count << " IDs are read from [" + grm_id_file + "]." << std::endl;

    // Every input is checked on its own: a duplicate ID inside a later GRM
    // miscounts its rows as surely as one inside the first.
    std::set<std::string> unique_ids;
    for (std::size_t i = 0; i < ids.ids_.size(); i++) {
        if (!unique_ids.insert(ids.ids_[i]).second) {
            LOGGER.e(0, "Duplicate individual ID found: \"" + ids.family_ids_[i] + "\t" +
                            ids.individual_ids_[i] + "\".");
        }
    }

    // The sample table comes from the first ID list. An empty id_map_ is not
    // the signal to fill it: it is also what an intersection with nothing in
    // common leaves behind, and filling it from a later list would bring back
    // the IDs the earlier lists had excluded.
    if (samples.family_ids_.empty()) samples = make_sample_table(ids);

    return ids;
}

dense_grm::MatrixData grm_merge::merge(const std::vector<Source>& sources,
                                       const std::vector<std::string>& common_ids) {
    const int count = common_ids.size();
    Eigen::MatrixXd weighted = Eigen::MatrixXd::Zero(count, count);
    Eigen::MatrixXd counts = Eigen::MatrixXd::Zero(count, count);
    for (const auto& source : sources) {
        std::vector<int> indices;
        lookup_indices(common_ids, source.ids_, indices);
        for (int i = 0; i < count; i++) {
            for (int j = 0; j <= i; j++) {
                if (indices[i] >= indices[j]) {
                    weighted(i, j) += source.data_.matrix_(indices[i], indices[j]) *
                                      source.data_.counts_(indices[i], indices[j]);
                    counts(i, j) += source.data_.counts_(indices[i], indices[j]);
                } else {
                    weighted(i, j) += source.data_.matrix_(indices[j], indices[i]) *
                                      source.data_.counts_(indices[j], indices[i]);
                    counts(i, j) += source.data_.counts_(indices[j], indices[i]);
                }
            }
        }
    }

    dense_grm::MatrixData merged = sources.back().data_;
    for (int i = 0; i < count; i++) {
        for (int j = 0; j <= i; j++) {
            if (counts(i, j) == 0) merged.matrix_(i, j) = 0;
            else merged.matrix_(i, j) = weighted(i, j) / counts(i, j);
            merged.counts_(i, j) = counts(i, j);
        }
    }
    LOGGER << "\n"
           << sources.size() << " GRMs have been merged together." << std::endl;
    return merged;
}

void grm_merge::merge(const std::string& grm_list_file, bool binary,
                      const std::string& output_prefix, bool output_binary) {
    const std::vector<std::string> grm_files = read_file_list(grm_list_file, true);

    Samples samples;
    for (const std::string& grm_file : grm_files) {
        const IdFile ids = read_ids(grm_file, false, samples);
        keep_id_map(ids.ids_, samples.id_map_, samples.keep_);
    }
    std::vector<std::string> common_ids;
    for (std::size_t i = 0; i < samples.keep_.size(); i++) {
        common_ids.push_back(samples.family_ids_[samples.keep_[i]] + ":" +
                             samples.individual_ids_[samples.keep_[i]]);
    }
    const int count = common_ids.size();
    if (count == 0) LOGGER.e(0, "no individual is in common among the GRM files.");
    LOGGER << count << " individuals in common in the GRM files." << std::endl;

    std::vector<Source> sources;
    sources.reserve(grm_files.size());
    for (std::size_t file_index = 0; file_index < grm_files.size(); file_index++) {
        LOGGER << "Reading the GRM from the " << file_index + 1 << "th file ..." << std::endl;
        const IdFile ids = read_ids(grm_files[file_index], true, samples);
        dense_grm::MatrixData data = dense_grm::read(
            grm_files[file_index], static_cast<int>(ids.ids_.size()), binary, false, false);
        sources.push_back({ids.ids_, std::move(data)});
    }
    const dense_grm::MatrixData merged = merge(sources, common_ids);

    const dense_grm::Output output{merged.matrix_, merged.counts_,
                                   samples.family_ids_, samples.individual_ids_, samples.keep_};
    dense_grm::write(output, output_prefix, output_binary);
}
