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

int split_fields(const std::string& str, std::vector<std::string>& fields,
                 std::string separator) {
    if (str.empty()) return 0;
    fields.clear();

    bool look = false;
    std::string str_buf;
    std::string symbol_pool = "`1234567890-=~!@#$%^&*()_+qwertyuiop[]\\asdfghjkl;'zxcvbnm,./QWERTYUIOP{}|ASDFGHJKL:\"ZXCVBNM<>? \t\n";
    std::string::size_type pos;

    for (char symbol : separator) {
        pos = symbol_pool.find(symbol);
        if (pos != std::string::npos) symbol_pool.erase(symbol_pool.begin() + pos);
    }

    for (char symbol : str) {
        if (symbol_pool.find(symbol) != std::string::npos) {
            if (!look) look = true;
            str_buf += symbol;
        } else if (look) {
            look = false;
            fields.push_back(str_buf);
            str_buf.clear();
        }
    }
    if (look) fields.push_back(str_buf);

    return fields.size();
}

std::string before_first(const std::string& str, const char separator) {
    int pos = str.find(separator);
    if (pos != -1) return std::string(str.begin(), str.begin() + pos);
    return std::string("");
}

std::string after_last(const std::string& str, const char separator) {
    int pos = str.find_last_of(separator);
    if (pos != -1) return std::string(str.begin() + pos + 1, str.end());
    return std::string("");
}

std::string field_at(const std::string& rst, int pos) {
    std::vector<std::string> split_parts;
    split_fields(rst, split_parts);
    return split_parts[pos];
}

void lookup_indices(const std::vector<std::string>& first,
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

void to_upper(std::string& str) {
    for (char& symbol : str) {
        if (symbol >= 'a' && symbol <= 'z') symbol += 'A' - 'a';
    }
}

void to_lower(std::string& str) {
    for (char& symbol : str) {
        if (symbol >= 'A' && symbol <= 'Z') symbol -= 'A' - 'a';
    }
}
