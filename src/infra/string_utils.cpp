/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   String splitting, slicing and case conversion helpers.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "infra/string_utils.h"

#include <map>
#include <string>
#include <vector>

int splitFields(const std::string& str, std::vector<std::string>& fields,
                std::string separator) {
    if (str.empty()) return 0;
    fields.clear();

    bool look = false;
    std::string strBuf;
    std::string symbolPool = "`1234567890-=~!@#$%^&*()_+qwertyuiop[]\\asdfghjkl;'zxcvbnm,./QWERTYUIOP{}|ASDFGHJKL:\"ZXCVBNM<>? \t\n";
    std::string::size_type pos;

    for (char symbol : separator) {
        pos = symbolPool.find(symbol);
        if (pos != std::string::npos) symbolPool.erase(symbolPool.begin() + pos);
    }

    for (char symbol : str) {
        if (symbolPool.find(symbol) != std::string::npos) {
            if (!look) look = true;
            strBuf += symbol;
        } else if (look) {
            look = false;
            fields.push_back(strBuf);
            strBuf.clear();
        }
    }
    if (look) fields.push_back(strBuf);

    return fields.size();
}

std::string beforeFirst(const std::string& str, const char separator) {
    int pos = str.find(separator);
    if (pos != -1) return std::string(str.begin(), str.begin() + pos);
    return std::string("");
}

std::string afterLast(const std::string& str, const char separator) {
    int pos = str.find_last_of(separator);
    if (pos != -1) return std::string(str.begin() + pos + 1, str.end());
    return std::string("");
}

std::string fieldAt(const std::string& rst, int pos) {
    std::vector<std::string> split_parts;
    splitFields(rst, split_parts);
    return split_parts[pos];
}

void lookupIndices(const std::vector<std::string>& first,
                   const std::vector<std::string>& second,
                   std::vector<int>& matches) {
    matches.clear();

    std::map<std::string, int> positions;
    const int num_ids = static_cast<int>(second.size());
    for (int i = 0; i < num_ids; i++) positions.insert(std::pair<std::string, int>(second[i], i));

    for (const auto& id : first) {
        const auto found = positions.find(id);
        matches.push_back(found == positions.end() ? -9 : found->second);
    }
}

void toUpper(std::string& str) {
    for (char& symbol : str) {
        if (symbol >= 'a' && symbol <= 'z') symbol += 'A' - 'a';
    }
}

void toLower(std::string& str) {
    for (char& symbol : str) {
        if (symbol >= 'A' && symbol <= 'Z') symbol -= 'A' - 'a';
    }
}
