#include "data/individual/RelationshipIO.h"

#include "infra/Logger.h"

#include <Eigen/Dense>
#include <zlib.h>

#include <cstddef>
#include <cstdio>
#include <fstream>
#include <ios>
#include <ostream>
#include <string>
#include <vector>

namespace relationship_io {

// The uncompressed matrix is written in 1 MiB blocks: one stream call per
// element paid a sentry test and a virtual call for every float.
constexpr std::size_t CHUNK_FLOATS = 1 << 18;

static void write_ids(
    const std::string& prefix,
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids,
    const std::string& matrix_file) {
    std::string filename = prefix + ".grm.id";
    std::ofstream output(filename);
    if (!output) LOGGER.e(0, "cannot open file [" + filename + "] to write.");
    for (size_t index = 0; index < family_ids.size(); index++) {
        output << family_ids[index] << "\t" << individual_ids[index] << '\n';
    }
    LOGGER << "IDs for the GRM file [" + matrix_file + "] have been saved in the file [" + filename + "]." << std::endl;
}

static std::string write_binary(
    const std::string& prefix,
    const Eigen::MatrixXd& matrix,
    const Eigen::MatrixXd& denominators) {
    std::string matrix_file = prefix + ".grm.bin";
    std::fstream matrix_output(matrix_file, std::ios::out | std::ios::binary);
    if (!matrix_output) LOGGER.e(0, "cannot open file [" + matrix_file + "] to write.");
    std::string count_file = prefix + ".grm.N.bin";
    std::fstream count_output(count_file, std::ios::out | std::ios::binary);
    if (!count_output) LOGGER.e(0, "cannot open file [" + count_file + "] to write.");

    int sample_count = matrix.rows();
    // Both matrices are buffered in 1 MiB blocks and flushed together, which
    // keeps the byte order of the previous per-element writes.
    std::vector<float> block;
    std::vector<float> count_block;
    block.reserve(CHUNK_FLOATS);
    count_block.reserve(CHUNK_FLOATS);
    const auto flush = [&]() {
        matrix_output.write(
            reinterpret_cast<const char*>(block.data()),
            static_cast<std::streamsize>(block.size() * sizeof(float)));
        count_output.write(
            reinterpret_cast<const char*>(count_block.data()),
            static_cast<std::streamsize>(count_block.size() * sizeof(float)));
        block.clear();
        count_block.clear();
    };
    for (int row = 0; row < sample_count; row++) {
        for (int column = 0; column <= row; column++) {
            block.push_back(static_cast<float>(matrix(row, column)));
            count_block.push_back(static_cast<float>(denominators(row, column)));
            if (block.size() == CHUNK_FLOATS || (row == sample_count - 1 && column == row)) flush();
        }
    }
    if (!matrix_output.good() || !count_output.good()) {
        LOGGER.e(0, "failed to write the relationship matrix [" + prefix + "].");
    }
    matrix_output.close();
    count_output.close();
    LOGGER << "GRM of " << sample_count << " individuals has been saved in the file [" + matrix_file + "] (in binary format)." << std::endl;
    LOGGER << "Number of SNPs to calculate the genetic relationship between each pair of individuals has been saved in the file [" + count_file + "] (in binary format)." << std::endl;
    return matrix_file;
}

static std::string write_gzip(
    const std::string& prefix,
    const Eigen::MatrixXd& matrix,
    const Eigen::MatrixXd& denominators) {
    std::string matrix_file = prefix + ".grm.gz";
    gzFile output = gzopen(matrix_file.c_str(), "wb");
    if (!output) LOGGER.e(0, "cannot open file [" + matrix_file + "] to write.");
    LOGGER << "Saving the genetic relationship matrix to the file [" + matrix_file + "] (in compressed text format)." << std::endl;
    // Format whole chunks instead of building a stream per element: the text
    // is byte-identical to iostream's scientific precision(6).
    std::string text;
    text.reserve(1 << 20);
    char line[128];
    const auto flush = [&]() {
        if (gzwrite(output, text.data(), static_cast<unsigned int>(text.size())) != static_cast<int>(text.size())) {
            gzclose(output);
            LOGGER.e(0, "failed to write [" + matrix_file + "].");
        }
        text.clear();
    };
    const int sample_count = static_cast<int>(matrix.rows());
    for (int row = 0; row < sample_count; row++) {
        for (int column = 0; column <= row; column++) {
            int written = std::snprintf(line, sizeof(line), "%d\t%d\t%.6e\t%.6e\n", row + 1, column + 1,
                                        denominators(row, column), matrix(row, column));
            // The formats cannot fill the buffer, but a failed or truncated
            // conversion would otherwise corrupt the file silently.
            if (written < 0 || static_cast<std::size_t>(written) >= sizeof(line)) {
                gzclose(output);
                LOGGER.e(0, "failed to write [" + matrix_file + "].");
            }
            text.append(line, static_cast<std::size_t>(written));
            if (text.size() >= (1 << 20) - 256 || (row == sample_count - 1 && column == row)) flush();
        }
    }
    if (gzclose(output) != Z_OK) LOGGER.e(0, "failed to close [" + matrix_file + "].");
    LOGGER << "The genetic relationship matrix has been saved in the file [" + matrix_file + "] (in compressed text format)." << std::endl;
    return matrix_file;
}

void write(
    const std::string& prefix,
    const std::vector<std::string>& family_ids,
    const std::vector<std::string>& individual_ids,
    const Eigen::MatrixXd& matrix,
    const Eigen::MatrixXd& denominators,
    bool binary) {
    if (family_ids.size() != individual_ids.size() || family_ids.size() != static_cast<size_t>(matrix.rows())) {
        LOGGER.e(0, "inconsistent relationship matrix and sample IDs.");
    }
    std::string matrix_file = binary ? write_binary(prefix, matrix, denominators) : write_gzip(prefix, matrix, denominators);
    write_ids(prefix, family_ids, individual_ids, matrix_file);
}

} // namespace relationship_io
