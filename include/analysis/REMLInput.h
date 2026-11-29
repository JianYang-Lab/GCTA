#ifndef REML_INPUT_H
#define REML_INPUT_H

#include <fstream>
#include <optional>
#include <string>
#include <vector>

namespace REMLInput {
    // IDs are FID:IID and values keep the raw fields exactly as they were read.
    // columnCount is the width established by the first line, which is not a
    // header and is read again as data.
    struct Rows {
        std::vector<std::string> ids;
        std::vector<std::vector<std::string>> values;
        int columnCount = 0;
    };

    struct Phenotypes {
        Rows rows;
        std::vector<std::string> familyIds;
        std::vector<std::string> individualIds;
    };

    struct Weights {
        std::vector<std::string> ids;
        std::vector<double> values;
    };

    // A row keeps either selected trait unless both are exactly -9 or NA.
    // Otherwise the selected trait alone decides. Raw trait strings, including
    // values such as NaN, are never converted or normalized here.
    Phenotypes readPhenotypes(const std::string &filename, int selectedTrait,
                              std::optional<int> secondTrait = std::nullopt);

    // Appends to rows and closes the stream, so callers that reuse a stream
    // keep the legacy append-and-close contract. Returns the last row width.
    int readFactor(std::ifstream &stream, Rows &rows);

    int readCovariates(const std::string &filename, Rows &rows, bool quantitative);
    int readEnvironmentalFactors(const std::string &filename, Rows &rows,
                                 bool continuous);

    // Only the first column is a weight; it must be one finite strtod token.
    // Other columns are required but their contents are never inspected.
    Weights readWeights(const std::string &filename);
}

#endif
