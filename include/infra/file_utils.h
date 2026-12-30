/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   File path, file size, byte and option-list helpers.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once

#include "infra/Logger.h"

#include <cstdint>
#include <cstdio>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

std::string get_file_name(const std::string& path);
std::string get_path_name(const std::string& path);
// Callers must pass a directory that already ends with a separator.
std::string join_path(const std::string& dir, const std::string& path);
uint64_t get_file_byte_size(FILE* file);
void require_file_exists(std::string filename);

void add_one_file_option(std::string key_store, std::string append_string, std::string key_name, std::map<std::string, std::vector<std::string>> options_in, std::map<std::string, std::string>& options);
void add_m_file_lists_option(std::string key_store, std::string append_string, std::string key_name, std::map<std::string, std::vector<std::string>> options_in, std::map<std::string, std::string>& options);

// Reads one name per line from a multi-file list, keeps the first occurrence of
// every entry, appends append_string when an entry does not already end with it
// and returns the names tab-joined; exits through the logger on an empty list.
std::string read_multi_file_list(const std::string& list_filename, const std::string& append_string);

// get the header of the text file; true: read a consistent header, false: unreadable stream,
// empty or comment/blank-only input, or header column count mismatching the content
bool get_list_header_new(std::ifstream* input, bool& ioerr, int& ncol, std::vector<std::string>& head, int& n_header);
bool read_txt_list(std::string file_name, int min_fields, std::vector<std::string>& head, int& n_header, std::map<int, std::vector<std::string>>& lists);

bool check_file_readable(std::string filename);

uint64_t get_file_size(FILE* file);

namespace infra {

// The separator join_path inserts between a directory and a path.
char path_separator();

// Seeks to the end of the file and returns its size in bytes, leaving the
// stream there for the caller to rewind. Both functions are implemented per
// operating system in src/infra/os/<os>/file_utils.cpp.
uint64_t end_position(FILE* file);

} // namespace infra

template <typename T>
void read_bytes(FILE* file, int num_item, T* destination) {
    const std::size_t num_items = static_cast<std::size_t>(num_item);
    if (num_items != fread(destination, sizeof(T), num_items, file)) {
        LOGGER.e(0, "on reading bgen file on position " + std::to_string(ftell(file)));
    }
}

template <typename T>
T read1_byte(FILE* file) {
    T destination;
    if (1 != fread(&destination, sizeof(T), 1, file)) {
        LOGGER.e(0, "on reading bgen file on position " + std::to_string(ftell(file)));
    }
    return destination;
}

template <typename T>
void add_one_val_option(std::string key_store, std::string key_name, std::map<std::string, std::vector<std::string>> options_in, std::map<std::string, T>& options, T def_val, T low_val, T up_val) {
    std::string cur_flag = key_name;
    T val = def_val;
    if (options_in.find(cur_flag) != options_in.end()) {
        auto option = options_in[cur_flag];
        if (option.size() == 1) {
            try {
                val = std::stod(option[0]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "illegal value in " + cur_flag + ".");
            }
            if (val < low_val || val > up_val) {
                LOGGER.e(0, cur_flag + " can't be smaller than " + std::to_string(low_val) + " or larger than " + std::to_string(up_val) + ".");
            }
        } else {
            LOGGER.e(0, "multiple value in " + cur_flag + " are not supported currently");
        }
    }
    options[key_store] = val;
}
