/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   File path separator and file positioning.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#include "infra/file_utils.h"

#include <cstdint>
#include <cstdio>

namespace infra {

char path_separator() {
    return '\\';
}

uint64_t end_position(FILE* file) {
    _fseeki64(file, 0, SEEK_END);
    return static_cast<uint64_t>(_ftelli64(file));
}

} // namespace infra
