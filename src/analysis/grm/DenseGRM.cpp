#include "analysis/grm/DenseGRM.h"

#include "infra/Logger.h"
#include "infra/GzipInputStream.h"
#include "infra/GzipOutputStream.h"

#include <cstddef>
#include <cstdio>
#include <fstream>
#include <ios>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

// The stream types used for the GRM files set failbit or badbit on a failed
// write and on a failed close, so one state test after each covers both.
void require_writable(const std::ostream& stream, const std::string& filename) {
    if (!stream) LOGGER.e(0, "cannot write to the file [" + filename + "].");
}

// Writes one buffered block. An unchecked write would leave a truncated GRM
// behind without any diagnostic when the disk is full.
void write_block(std::ostream& stream, const char* data, std::size_t size, const std::string& filename) {
    stream.write(data, static_cast<std::streamsize>(size));
    require_writable(stream, filename);
}

// Closes the stream and reports a failure of its final flush: a file small
// enough to sit in the stream buffer is first written here.
template <typename Stream>
void close_file(Stream& stream, const std::string& filename) {
    stream.close();
    require_writable(stream, filename);
}

dense_grm::MatrixData read_binary(const std::string& input_prefix, int sample_count, bool skip_counts) {
    const std::string matrix_filename = input_prefix + ".grm.bin";
    std::ifstream matrix_file(matrix_filename, std::ios::in | std::ios::binary);
    if (!matrix_file.is_open()) LOGGER.e(0, "cannot open the file [" + matrix_filename + "] to read.");

    dense_grm::MatrixData data;
    data.matrix_.resize(sample_count, sample_count);
    LOGGER << "Reading the GRM from [" + matrix_filename + "]." << std::endl;
    float value = 0.0;
    for (int i = 0; i < sample_count; i++) {
        for (int j = 0; j <= i; j++) {
            if (!matrix_file.read(reinterpret_cast<char*>(&value), sizeof(float))) {
                LOGGER.e(0, "Is the size of the [" + matrix_filename + "] file incorrect?");
            }
            data.matrix_(j, i) = data.matrix_(i, j) = value;
        }
    }
    matrix_file.close();

    if (!skip_counts) {
        const std::string count_filename = input_prefix + ".grm.N.bin";
        std::ifstream count_file(count_filename, std::ios::in | std::ios::binary);
        if (!count_file.is_open()) LOGGER.e(0, "cannot open the file [" + count_filename + "] to read.");
        data.counts_.resize(sample_count, sample_count);
        LOGGER << "Reading the number of SNPs for the GRM from [" + count_filename + "]." << std::endl;
        value = 0.0;
        for (int i = 0; i < sample_count; i++) {
            for (int j = 0; j <= i; j++) {
                if (!count_file.read(reinterpret_cast<char*>(&value), sizeof(float))) {
                    LOGGER.e(0, "Is the size of the [" + count_filename + "] file incorrect?");
                }
                data.counts_(j, i) = data.counts_(i, j) = value;
            }
        }
        count_file.close();
    }
    LOGGER << "GRM for " << sample_count << " individuals are included from [" + matrix_filename + "]." << std::endl;
    return data;
}

dense_grm::MatrixData read_gzip(const std::string& input_prefix, int sample_count, bool within_family) {
    const std::string matrix_filename = input_prefix + ".grm.gz";
    GzipInputStream matrix_file;
    matrix_file.open(matrix_filename.c_str());
    if (!matrix_file.is_open()) LOGGER.e(0, "cannot open the file [" + matrix_filename + "] to read.");

    std::string line;
    long first = 0;
    long second = 0;
    long line_count = 0;
    double value = 0.0;
    double count = 0.0;
    const std::string error = "failed to read [" + matrix_filename + "]. The format of the GRM file has been changed?\nError occurs in line:\n";
    LOGGER << "Reading the GRM from [" + matrix_filename + "]." << std::endl;
    dense_grm::MatrixData data;
    data.matrix_.resize(sample_count, sample_count);
    data.counts_.resize(sample_count, sample_count);
    while (std::getline(matrix_file, line)) {
        // The legacy bounded getline dropped a final line without a newline.
        if (matrix_file.eof()) break;
        std::stringstream line_stream(line);
        if (!(line_stream >> first)) LOGGER.e(0, error + line);
        if (!(line_stream >> second)) LOGGER.e(0, error + line);
        if (!(line_stream >> count)) LOGGER.e(0, error + line);
        if (!(line_stream >> value)) LOGGER.e(0, error + line);
        if (first < second || first > sample_count || second > sample_count) LOGGER.e(0, error + line);
        if (count == 0) LOGGER << "Warning: " << line << std::endl;
        data.counts_(first - 1, second - 1) = data.counts_(second - 1, first - 1) = count;
        data.matrix_(first - 1, second - 1) = data.matrix_(second - 1, first - 1) = value;
        line_count++;
        std::string extra;
        if (line_stream >> extra) LOGGER.e(0, error + line);
    }
    matrix_file.close();
    if (!within_family && line_count != static_cast<long>(sample_count) * (sample_count + 1) * 0.5) {
        std::stringstream message;
        message << "there are " << line_count << " lines in the [" << matrix_filename << "] file. The expected number of lines is "
                << static_cast<long>(sample_count * (sample_count + 1) * 0.5) << "." << std::endl;
        LOGGER.e(0, message.str());
    }
    LOGGER << "GRM for " << sample_count << " individuals are included from [" + matrix_filename + "]." << std::endl;
    return data;
}

} // namespace

dense_grm::MatrixData dense_grm::read(const std::string& input_prefix, int sample_count, bool binary,
                                      bool skip_counts, bool within_family) {
    return binary ? read_binary(input_prefix, sample_count, skip_counts)
                  : read_gzip(input_prefix, sample_count, within_family);
}

void dense_grm::write(const Output& output, const std::string& output_prefix, bool binary) {
    std::string grm_file;
    const int num_kept = static_cast<int>(output.keep_.size());
    if (binary) {
        // One 4-byte stream write per element paid a sentry and a virtual
        // call for every value; buffer a block and write it whole instead.
        // The float values keep their order and representation, so the byte
        // sequence is unchanged.
        const auto write_triangle = [](std::ostream& stream, const std::string& filename, const auto& matrix, int rows) {
            std::vector<float> block;
            block.reserve(1 << 18);
            const auto flush = [&]() {
                write_block(stream, reinterpret_cast<const char*>(block.data()), block.size() * sizeof(float), filename);
                block.clear();
            };
            for (int i = 0; i < rows; i++) {
                for (int j = 0; j <= i; j++) {
                    block.push_back(static_cast<float>(matrix(i, j)));
                    if (block.size() == block.capacity()) flush();
                }
            }
            if (!block.empty()) flush();
        };

        grm_file = output_prefix + ".grm.bin";
        std::fstream matrix_file(grm_file, std::ios::out | std::ios::binary);
        if (!matrix_file) LOGGER.e(0, "cannot open the file [" + grm_file + "] to write.");
        write_triangle(matrix_file, grm_file, output.matrix_, num_kept);
        close_file(matrix_file, grm_file);
        LOGGER << "GRM of " << output.keep_.size() << " individuals has been saved in the file [" + grm_file + "] (in binary format)." << std::endl;

        const std::string count_file = output_prefix + ".grm.N.bin";
        std::fstream count_stream(count_file, std::ios::out | std::ios::binary);
        if (!count_stream) LOGGER.e(0, "cannot open the file [" + count_file + "] to write.");
        write_triangle(count_stream, count_file, output.counts_, num_kept);
        close_file(count_stream, count_file);
        LOGGER << "Number of SNPs to calculate the genetic relationship between each pair of individuals has been saved in the file [" + count_file + "] (in binary format)." << std::endl;
    } else {
        grm_file = output_prefix + ".grm.gz";
        GzipOutputStream matrix_file;
        matrix_file.open(grm_file.c_str());
        if (!matrix_file.is_open()) LOGGER.e(0, "cannot open the file [" + grm_file + "] to write.");
        LOGGER << "Saving the genetic relationship matrix to the file [" + grm_file + "] (in compressed text format)." << std::endl;
        // Buffer and format whole chunks instead of inserting every element
        // through the stream: the text stays byte-identical to iostream's
        // scientific precision(6), but the per-element sentry and virtual
        // stream overhead disappears.
        std::string text;
        text.reserve(1 << 20);
        char line[256];
        const auto flush = [&]() {
            if (!text.empty()) {
                write_block(matrix_file, text.data(), text.size(), grm_file);
                text.clear();
            }
        };
        for (int i = 0; i < num_kept; i++) {
            for (int j = 0; j <= i; j++) {
                int written;
                if (output.counts_.rows() > 0) {
                    written = std::snprintf(line, sizeof(line), "%d\t%d\t%.6e\t%.6e\n", i + 1, j + 1,
                                            static_cast<double>(output.counts_(i, j)), output.matrix_(i, j));
                } else {
                    written = std::snprintf(line, sizeof(line), "%d\t%d\t0\t%.6e\n", i + 1, j + 1, output.matrix_(i, j));
                }
                // The formats cannot fill the buffer, but a failed or truncated
                // conversion would otherwise corrupt the file silently.
                if (written < 0 || static_cast<std::size_t>(written) >= sizeof(line)) {
                    LOGGER.e(0, "cannot format a line of the file [" + grm_file + "].");
                }
                text.append(line, static_cast<std::size_t>(written));
                if (text.size() >= (1 << 20) - 256) flush();
            }
        }
        flush();
        close_file(matrix_file, grm_file);
        LOGGER << "The genetic relationship matrix has been saved in the file [" + grm_file + "] (in compressed text format)." << std::endl;
    }

    const std::string id_file = output_prefix + ".grm.id";
    std::ofstream ids(id_file);
    if (!ids) LOGGER.e(0, "cannot open the file [" + id_file + "] to write.");
    for (int sample : output.keep_) ids << output.family_ids_[sample] + "\t" + output.individual_ids_[sample] << std::endl;
    close_file(ids, id_file);
    LOGGER << "IDs for the GRM file [" + grm_file + "] have been saved in the file [" + id_file + "]." << std::endl;
}
