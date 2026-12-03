/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   IO or option helper functions;

   Developed by Zhili Zheng<zhilizheng@outlook.com>, 2017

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

void addOneFileOption(std::string key_store, std::string append_string, std::string key_name, std::map<std::string, std::vector<std::string>> options_in, std::map<std::string, std::string>& options);
void addMFileListsOption(std::string key_store, std::string append_string, std::string key_name, std::map<std::string, std::vector<std::string>> options_in, std::map<std::string, std::string>& options);

// get the header of the text file; true: get success, false: only string start with #
bool getListHeaderNew(std::ifstream* input, bool& ioerr, int& ncol, std::vector<std::string>& head, int& nHeader);
bool readTxtList(std::string fileName, int minFields, std::vector<std::string>& head, int& nHeader, std::map<int, std::vector<std::string>>& lists);

bool checkFileReadable(std::string filename);

uint64_t getFileSize(FILE* file);

template <typename T>
void readBytes(FILE* file, int num_item, T* destination) {
    const std::size_t numItems = static_cast<std::size_t>(num_item);
    if (numItems != fread(destination, sizeof(T), numItems, file)) {
        LOGGER.e(0, "on reading bgen file on position " + std::to_string(ftell(file)));
    }
}

template <typename T>
T read1Byte(FILE* file) {
    T destination;
    if (1 != fread(&destination, sizeof(T), 1, file)) {
        LOGGER.e(0, "on reading bgen file on position " + std::to_string(ftell(file)));
    }
    return destination;
}

template <typename T>
void addOneValOption(std::string key_store, std::string key_name, std::map<std::string, std::vector<std::string>> options_in, std::map<std::string, T>& options, T defVal, T lowVal, T upVal) {
    std::string curFlag = key_name;
    T val = defVal;
    if (options_in.find(curFlag) != options_in.end()) {
        auto option = options_in[curFlag];
        if (option.size() == 1) {
            try {
                val = std::stod(option[0]);
            } catch (std::invalid_argument&) {
                LOGGER.e(0, "illegal value in " + curFlag + ".");
            }
            if (val < lowVal || val > upVal) {
                LOGGER.e(0, curFlag + " can't be smaller than " + std::to_string(lowVal) + " or larger than " + std::to_string(upVal) + ".");
            }
        } else {
            LOGGER.e(0, "multiple value in " + curFlag + " are not supported currently");
        }
    }
    options[key_store] = val;
}
