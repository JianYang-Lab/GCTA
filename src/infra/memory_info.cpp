/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Process memory information helpers.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "infra/memory_info.h"

#include <cstdlib>
#include <limits>

int parse_line(char* line) {
    if (line == nullptr) return -1;
    const char* cursor = line;
    while (*cursor != '\0' && (*cursor < '0' || *cursor > '9')) cursor++;
    if (*cursor == '\0') return -1;

    char* end = nullptr;
    const long value = std::strtol(cursor, &end, 10);
    if (end == cursor || value > std::numeric_limits<int>::max()) return -1;
    return static_cast<int>(value);
}
