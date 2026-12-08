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

#include "infra/file_utils.h"

#include "infra/Logger.h"

#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/join.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

std::string get_file_name(const std::string& path) {
    auto index = path.find_last_of("\\/");
    if (index == std::string::npos) {
        return path;
    } else {
        return path.substr(index + 1);
    }
}

// get the path without the last slash
std::string get_path_name(const std::string& path) {
    auto index = path.find_last_of("\\/");
    if (index == std::string::npos) {
        return "";
    } else {
        return path.substr(0, index);
    }
}

std::string join_path(const std::string& dir, const std::string& path) {
    #ifdef WIN32
    std::string sep = "\\";
    #else
    std::string sep = "/";
    #endif
    if (dir.empty()) {
        return path;
    } else if (dir.back() == '/' || dir.back() == '\\') {
        return dir + path;
    } else {
        return dir + sep + path;
    }
}

uint64_t get_file_byte_size(FILE* file) {
    uint64_t f_size;
#ifdef _WIN32
    _fseeki64(file, 0, SEEK_END);
    f_size = _ftelli64(file);
#else
    fseeko(file, 0, SEEK_END);
    f_size = ftello(file);
#endif
    rewind(file);
    return f_size;
}

void require_file_exists(std::string filename) {
    std::ifstream ifile(filename.c_str());
    if (!ifile) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
}

void add_one_file_option(std::string key_store, std::string append_string, std::string key_name, std::map<std::string, std::vector<std::string>> options_in, std::map<std::string, std::string>& options) {
    if (options_in.find(key_name) != options_in.end()) {
        if (options_in[key_name].size() == 1) {
            options[key_store] = options_in[key_name][0] + append_string;
        } else if (options_in[key_name].size() > 1) {
            options[key_store] = options_in[key_name][0] + append_string;
            LOGGER.w(0, "There are multiple " + key_name + ". Only the first item will be used in the analysis.");
        } else {
            LOGGER.e(0, "no " + key_name + " parameter found");
        }
        if (!check_file_readable(options[key_store])) {
            LOGGER.e(0, key_name + " " + options[key_store] + " not found");
        }
    }
}

std::string read_multi_file_list(const std::string& list_filename, const std::string& append_string) {
    std::vector<std::string> file_names;
    std::ifstream list_file(list_filename);
    std::string line;
    while (std::getline(list_file, line)) {
        std::istringstream iss(line);
        std::string file_name;
        if (!(iss >> file_name)) {
            continue;
        }
        boost::replace_all(file_name, "\r", "");
        file_names.push_back(file_name);
    }
    list_file.close();

    if (file_names.size() == 0) {
        LOGGER.e(0, "no item in [" + list_filename + "].");
    }

    std::set<std::string> unique_mfiles;
    auto ends = std::remove_if(file_names.begin(), file_names.end(),
                               [&unique_mfiles](const std::string& item) {
                                   if (unique_mfiles.find(item) != unique_mfiles.end()) {
                                       return true;
                                   }
                                   unique_mfiles.insert(item);
                                   return false;
                               });
    file_names.erase(ends, file_names.end());

    std::vector<std::string> mc_files;
    for (auto& file_name : file_names) {
        std::string t2_fname;
        if (file_name.size() < append_string.size()) {
            t2_fname = file_name + append_string;
        } else {
            std::string ext = file_name.substr(file_name.size() - append_string.size());
            if (ext == append_string) {
                t2_fname = file_name;
            } else {
                t2_fname = file_name + append_string;
            }
        }
        mc_files.push_back(t2_fname);
    }

    return boost::algorithm::join(mc_files, "\t");
}

void add_m_file_lists_option(std::string key_store, std::string append_string, std::string key_name, std::map<std::string, std::vector<std::string>> options_in, std::map<std::string, std::string>& options) {
    std::string list_filename;
    if (options_in.find(key_name) != options_in.end()) {
        if (options_in[key_name].size() == 1) {
            list_filename = options_in[key_name][0];
        } else if (options_in[key_name].size() > 1) {
            list_filename = options_in[key_name][0];
            LOGGER.w(0, "There are multiple " + key_name + ". Only the first item will be used in the analysis.");
        } else {
            LOGGER.e(0, "no " + key_name + " parameter found");
        }

        options[key_store] = read_multi_file_list(list_filename, append_string);
    }
}

// get the header line
// return true:   success, head empty, means no head line; ifstream will be set to the first line of contents
//        false:  fail to get header. ncol = 0: all comment header, or contains blank line in the header;
//                                    ncol != 0: head is inconsistent with contents
//
bool get_list_header_new(std::ifstream* input, bool& ioerr, int& ncol, std::vector<std::string>& head, int& n_header) {
    int start_byte = 0;
    ioerr = false;
    ncol = 0;
    std::string line;
    uint64_t pre_pos = 0;
    std::string pre_line;
    if (!input->good()) {
        ioerr = true;
        return false;
    }
    std::size_t found = std::string::npos;
    int cur_read_line = 0;
    while (std::getline(*input, line)) {
        cur_read_line++;
        found = line.find_first_not_of("\r\t ");
        if (found != std::string::npos && line.at(found) == '#') {
            pre_line = line;
            pre_pos = input->tellg();
            continue;
        } else {
            break;
        }
    }

    // An empty stream or a stream with only comment or blank lines has no header.
    if (line.empty() || found == std::string::npos) {
        n_header = cur_read_line;
        return false;
    }

    std::vector<std::string> line_elements;
    boost::split(line_elements, line, boost::is_any_of("\t "));
    int ncol_con = line_elements.size();

    ncol = ncol_con;
    start_byte = pre_pos;
    n_header = cur_read_line - 1;

    if (!pre_line.empty()) {
        std::vector<std::string> line_elements_head;
        boost::split(line_elements_head, pre_line, boost::is_any_of("\t "));
        int ncol_head = line_elements_head.size();
        boost::replace_all(line_elements_head[ncol_head - 1], "\r", "");
        if (ncol_head != ncol_con) {
            return false;
        } else {
            head = line_elements_head;
        }
    }
    input->clear();
    input->seekg(start_byte);
    return true;
}

bool read_txt_list(std::string file_name, int min_fields, std::vector<std::string>& head, int& n_header, std::map<int, std::vector<std::string>>& lists) {
    std::ifstream input(file_name.c_str());
    int ncol;
    bool ioerr;
    if (get_list_header_new(&input, ioerr, ncol, head, n_header)) {
        if (ncol < min_fields) {
            LOGGER.e(0, "the number of fields in [" + file_name + "] is less than " + std::to_string(min_fields) + ".");
        }
        // init the list;
        for (int i = 0; i < ncol; i++) {
            lists[i] = {};
        }
        std::string line;
        int line_number = n_header;
        while (std::getline(input, line)) {
            line_number++;
            std::vector<std::string> line_elements;
            boost::split(line_elements, line, boost::is_any_of("\t "));
            boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
            const int num_elements = static_cast<int>(line_elements.size());
            if (num_elements < ncol) {
                LOGGER.e(0, "the file [" + file_name + "] contains different number of elements in line " + std::to_string(line_number) + ".");
            } else if (num_elements > ncol) {
                LOGGER.w(0, "the file [" + file_name + "] contains extra number of elements in line " + std::to_string(line_number) + ".");
            }
            for (int i = 0; i < ncol; i++) {
                lists[i].emplace_back(line_elements[i]);
            }
        }
        input.close();
        return true;
    } else {
        if (ioerr) {
            LOGGER.e(0, "can't read [" + file_name + "].");
        }
        if (ncol == 0) {
            LOGGER.e(0, "blank header line or no valid text data.");
        } else {
            LOGGER.e(0, "data are inconsistent with the headers.");
        }
        input.close();
        return false;
    }
}

bool check_file_readable(std::string filename) {
    std::ifstream file_stream(filename.c_str());
    return file_stream.good();
}

uint64_t get_file_size(FILE* file) {
    if (file == nullptr) {
        return 0;
    }
#ifdef _WIN32
    _fseeki64(file, 0, SEEK_END);
    uint64_t f_size = _ftelli64(file);
#else
    fseeko(file, 0, SEEK_END);
    uint64_t f_size = ftello(file);
#endif
    rewind(file);
    return f_size;
}
