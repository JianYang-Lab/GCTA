/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   File path and file size helpers.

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

#include <cstdint>
#include <cstdio>
#include <fstream>
#include <string>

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
