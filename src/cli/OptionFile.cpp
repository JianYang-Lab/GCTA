#include "cli/OptionFile.h"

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

void addOneFileOption(std::string key_store, std::string append_string, std::string key_name, std::map<std::string, std::vector<std::string>> options_in, std::map<std::string, std::string>& options) {
    if (options_in.find(key_name) != options_in.end()) {
        if (options_in[key_name].size() == 1) {
            options[key_store] = options_in[key_name][0] + append_string;
        } else if (options_in[key_name].size() > 1) {
            options[key_store] = options_in[key_name][0] + append_string;
            LOGGER.w(0, "There are multiple " + key_name + ". Only the first item will be used in the analysis.");
        } else {
            LOGGER.e(0, "no " + key_name + " parameter found");
        }
        if (!checkFileReadable(options[key_store])) {
            LOGGER.e(0, key_name + " " + options[key_store] + " not found");
        }
    }
}

void addMFileListsOption(std::string key_store, std::string append_string, std::string key_name, std::map<std::string, std::vector<std::string>> options_in, std::map<std::string, std::string>& options) {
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

        if (file_names.size() > 0) {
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

            options[key_store] = boost::algorithm::join(mc_files, "\t");
        } else {
            LOGGER.e(0, "no item in [" + list_filename + "].");
        }
    }
}

// get the header line
// return true:   success, head empty, means no head line; ifstream will be set to the first line of contents
//        false:  fail to get header. ncol = 0: all comment header, or contains blank line in the header;
//                                    ncol != 0: head is inconsistent with contents
//
bool getListHeaderNew(std::ifstream* input, bool& ioerr, int& ncol, std::vector<std::string>& head, int& nHeader) {
    int startByte = 0;
    ioerr = false;
    ncol = 0;
    std::string line;
    uint64_t prePos = 0;
    std::string preLine;
    if (!input->good()) {
        ioerr = true;
        return false;
    }
    std::size_t found = std::string::npos;
    int curReadLine = 0;
    while (std::getline(*input, line)) {
        curReadLine++;
        found = line.find_first_not_of("\r\t ");
        if (found != std::string::npos && line.at(found) == '#') {
            preLine = line;
            prePos = input->tellg();
            continue;
        } else {
            break;
        }
    }

    // An empty stream or a stream with only comment or blank lines has no header.
    if (line.empty() || found == std::string::npos) {
        nHeader = curReadLine;
        return false;
    }

    std::vector<std::string> line_elements;
    boost::split(line_elements, line, boost::is_any_of("\t "));
    int ncol_con = line_elements.size();

    ncol = ncol_con;
    startByte = prePos;
    nHeader = curReadLine - 1;

    if (!preLine.empty()) {
        std::vector<std::string> line_elements_head;
        boost::split(line_elements_head, preLine, boost::is_any_of("\t "));
        int ncol_head = line_elements_head.size();
        boost::replace_all(line_elements_head[ncol_head - 1], "\r", "");
        if (ncol_head != ncol_con) {
            return false;
        } else {
            head = line_elements_head;
        }
    }
    input->clear();
    input->seekg(startByte);
    return true;
}

bool readTxtList(std::string fileName, int minFields, std::vector<std::string>& head, int& nHeader, std::map<int, std::vector<std::string>>& lists) {
    std::ifstream input(fileName.c_str());
    int ncol;
    bool ioerr;
    if (getListHeaderNew(&input, ioerr, ncol, head, nHeader)) {
        if (ncol < minFields) {
            LOGGER.e(0, "the number of fields in [" + fileName + "] is less than " + std::to_string(minFields) + ".");
        }
        // init the list;
        for (int i = 0; i < ncol; i++) {
            lists[i] = {};
        }
        std::string line;
        int line_number = nHeader;
        while (std::getline(input, line)) {
            line_number++;
            std::vector<std::string> line_elements;
            boost::split(line_elements, line, boost::is_any_of("\t "));
            boost::replace_all(line_elements[line_elements.size() - 1], "\r", "");
            const int numElements = static_cast<int>(line_elements.size());
            if (numElements < ncol) {
                LOGGER.e(0, "the file [" + fileName + "] contains different number of elements in line " + std::to_string(line_number) + ".");
            } else if (numElements > ncol) {
                LOGGER.w(0, "the file [" + fileName + "] contains extra number of elements in line " + std::to_string(line_number) + ".");
            }
            for (int i = 0; i < ncol; i++) {
                lists[i].emplace_back(line_elements[i]);
            }
        }
        input.close();
        return true;
    } else {
        if (ioerr) {
            LOGGER.e(0, "can't read [" + fileName + "].");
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

bool checkFileReadable(std::string filename) {
    std::ifstream file_stream(filename.c_str());
    return file_stream.good();
}

uint64_t getFileSize(FILE* file) {
    if (file == nullptr) {
        return 0;
    }
    fseek(file, 0, SEEK_END);
    uint64_t f_size = ftell(file);
    rewind(file);
    return f_size;
}
