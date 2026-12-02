/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Utils.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include <infra/utils.hpp>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <vector>

#if defined(__unix__) || defined(__APPLE__)
#include <unistd.h>

#endif

std::string getHostName() {
    char* env_value = nullptr;
    std::string computerName;

#if defined(WIN32) || defined(_WIN32) || defined(_WIN64)
    env_value = getenv("COMPUTERNAME");
    if (env_value != nullptr) {
        computerName = env_value;
    }
#else
    env_value = getenv("HOSTNAME");
    if (env_value != nullptr) {
        computerName = env_value;
    } else {
        env_value = new char[512];
        if (gethostname(env_value, 512) == 0) {
            computerName = env_value;
        }
        delete[] env_value;
    }
#endif
    return computerName;
}

std::string getOSName() {
    #ifdef _WIN64
    return "Windows";
    #elif __linux__
    return "Linux";
    #elif __APPLE__ || __MACH__
    return "Mac";
    #else
    return "Other";
    #endif
}

std::string getSSEvar() {
    #ifdef __AVX512F__
    return "avx512";
    #elif __AVX2__
    return "avx2";
    #elif __AVX__
    return "avx";
    #elif __SSE4_1
    return "sse4";
    #elif __SSE2__
    return "sse2";
    #else
    return "unknown";
    #endif
}

std::string getLocalTime() {
    auto now = std::chrono::system_clock::now();
    auto now_c = std::chrono::system_clock::to_time_t(now);
    auto tm = std::put_time(std::localtime(&now_c), "%T %Z on %a %b %d %Y");
    std::ostringstream oss;
    oss << tm;
    return oss.str();
}

std::string getFileName(const std::string& path) {
    auto index = path.find_last_of("\\/");
    if (index == std::string::npos) {
        return path;
    } else {
        return path.substr(index + 1);
    }
}

// get the path without the last slash
std::string getPathName(const std::string& path) {
    auto index = path.find_last_of("\\/");
    if (index == std::string::npos) {
        return "";
    } else {
        return path.substr(0, index);
    }
}

std::string joinPath(const std::string& dir, const std::string& path) {
    #ifdef WIN32
    std::string sep = "\\";
    #else
    std::string sep = "/";
    #endif
    if (dir.empty()) {
        return path;
    } else {
        return dir + path;
    }
}

uint64_t getFileByteSize(FILE* file) {
    uint64_t f_size;
    fseek(file, 0, SEEK_END);
    f_size = ftell(file);
    rewind(file);
    return f_size;
}

void keep_id_map(const std::vector<std::string>& idList, std::map<std::string, int>& idMap, std::vector<int>& keep) {
    std::map<std::string, int> remaining(idMap);
    for (const std::string& id : idList) remaining.erase(id);
    for (const auto& item : remaining) idMap.erase(item.first);
    keep.clear();
    for (const auto& item : idMap) keep.push_back(item.second);
    std::stable_sort(keep.begin(), keep.end());
}

void remove_id_map(const std::vector<std::string>& idList, std::map<std::string, int>& idMap, std::vector<int>& keep) {
    for (const std::string& id : idList) idMap.erase(id);
    keep.clear();
    for (const auto& item : idMap) keep.push_back(item.second);
    std::stable_sort(keep.begin(), keep.end());
}

std::vector<int> membership_mask(const std::vector<std::string>& ids,
                                 const std::map<std::string, int>& index) {
    std::vector<int> mask(ids.size());
    for (size_t i = 0; i < ids.size(); i++) {
        mask[i] = index.find(ids[i]) == index.end() ? 0 : 1;
    }
    return mask;
}
