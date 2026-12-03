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

#include "individual/IdMap.h"

#include <algorithm>
#include <map>
#include <string>
#include <vector>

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
