#pragma once

#include <fstream>
#include <optional>
#include <string>
#include <vector>

namespace reml_input {
// IDs are FID:IID and values keep the raw fields exactly as they were read.
// column_count_ is the width established by the first line, which is not a
// header and is read again as data.
struct Rows {
    std::vector<std::string> ids_;
    std::vector<std::vector<std::string>> values_;
    int column_count_ = 0;
};

struct Phenotypes {
    Rows rows_;
    std::vector<std::string> family_ids_;
    std::vector<std::string> individual_ids_;
};

struct Weights {
    std::vector<std::string> ids_;
    std::vector<double> values_;
};

// A row keeps either selected trait unless both are exactly -9 or NA.
// Otherwise the selected trait alone decides. Raw trait strings, including
// values such as NaN, are never converted or normalized here.
Phenotypes read_phenotypes(const std::string& filename, int selected_trait,
                           std::optional<int> second_trait = std::nullopt);

// Appends to rows and closes the stream, so callers that reuse a stream
// keep the legacy append-and-close contract. Returns the last row width.
int read_factor(std::ifstream& stream, Rows& rows);

int read_covariates(const std::string& filename, Rows& rows, bool quantitative);
int read_environmental_factors(const std::string& filename, Rows& rows,
                               bool continuous);

// Only the first column is a weight; it must be one finite strtod token.
// Other columns are required but their contents are never inspected.
Weights read_weights(const std::string& filename);
} // namespace reml_input
