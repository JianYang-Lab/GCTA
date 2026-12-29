#pragma once

#include "analysis/grm/DenseGRM.h"

#include <iosfwd>
#include <map>
#include <string>
#include <vector>

namespace grm_merge {
struct Source {
    std::vector<std::string> ids_;
    dense_grm::MatrixData data_;
};

struct IdFile {
    std::vector<std::string> family_ids_;
    std::vector<std::string> individual_ids_;
    std::vector<std::string> ids_;
};

struct Samples {
    std::vector<std::string> family_ids_;
    std::vector<std::string> individual_ids_;
    std::vector<int> keep_;
    std::map<std::string, int> id_map_;
};

// The sample table numbers each IdFile key ids.ids_[i] at row i: keep_[i] == i and
// id_map_[ids.ids_[i]] == i, with family_ids_[i] and individual_ids_[i] naming it and
// the first index kept on a repeated key.
Samples make_sample_table(IdFile ids);

std::vector<std::string> read_file_names(std::istream& input);
std::vector<std::string> read_file_list(const std::string& grm_list_file, bool out_log);
IdFile read_ids(const std::string& grm_file, bool out_id_log, Samples& samples);

dense_grm::MatrixData merge(const std::vector<Source>& sources,
                            const std::vector<std::string>& common_ids);
void merge(const std::string& grm_list_file, bool binary,
           const std::string& output_prefix, bool output_binary);
} // namespace grm_merge
