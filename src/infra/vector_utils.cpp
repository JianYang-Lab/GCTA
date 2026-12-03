/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Sorting, indexing and formatting helpers for std::vector.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "infra/vector_utils.h"

#include <map>
#include <string>
#include <vector>

std::vector<int> membership_mask(const std::vector<std::string>& ids,
                                 const std::map<std::string, int>& index) {
    std::vector<int> mask(ids.size());
    for (size_t i = 0; i < ids.size(); i++) {
        mask[i] = index.find(ids[i]) == index.end() ? 0 : 1;
    }
    return mask;
}
