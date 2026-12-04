/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Helpers for keeping and removing samples in an ID map.

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "data/individual/IdMap.h"

#include <algorithm>
#include <map>
#include <string>
#include <vector>

void keep_id_map(const std::vector<std::string>& id_list, std::map<std::string, int>& id_map, std::vector<int>& keep) {
    std::map<std::string, int> remaining(id_map);
    for (const std::string& id : id_list) remaining.erase(id);
    for (const auto& item : remaining) id_map.erase(item.first);
    keep.clear();
    for (const auto& item : id_map) keep.push_back(item.second);
    std::stable_sort(keep.begin(), keep.end());
}

void remove_id_map(const std::vector<std::string>& id_list, std::map<std::string, int>& id_map, std::vector<int>& keep) {
    for (const std::string& id : id_list) id_map.erase(id);
    keep.clear();
    for (const auto& item : id_map) keep.push_back(item.second);
    std::stable_sort(keep.begin(), keep.end());
}
