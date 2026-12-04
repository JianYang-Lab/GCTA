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

#include <cstdio>
#include <cstdlib>
#include <cstring>

int parse_line(char* line) {
    // This assumes that a digit will be found and the line ends in " Kb".
    int i = strlen(line);
    const char* cursor = line;
    while (*cursor < '0' || *cursor > '9') cursor++;
    line[i - 3] = '\0';
    i = atoi(cursor);
    return i;
}

// limit to 2TB
int get_v_mem_kb() { // Note: this value is in KB!
    FILE* file = fopen("/proc/self/status", "r");
    int result = -1;
    char line[128];

    while (fgets(line, 128, file) != nullptr) {
        if (strncmp(line, "VmSize:", 7) == 0) {
            result = parse_line(line);
            break;
        }
    }
    fclose(file);
    return result;
}

int get_mem_kb() {
    FILE* file = fopen("/proc/self/status", "r");
    int result = -1;
    char line[128];

    while (fgets(line, 128, file) != nullptr) {
        if (strncmp(line, "VmRSS:", 6) == 0) {
            result = parse_line(line);
            break;
        }
    }
    fclose(file);
    return result;
}

int get_mem_peak_kb() {
    FILE* file = fopen("/proc/self/status", "r");
    int result = -1;
    char line[128];

    while (fgets(line, 128, file) != nullptr) {
        if (strncmp(line, "VmHWM:", 6) == 0) {
            result = parse_line(line);
            break;
        }
    }
    fclose(file);
    return result;
}

int get_vm_peak_kb() {
    FILE* file = fopen("/proc/self/status", "r");
    int result = -1;
    char line[128];

    while (fgets(line, 128, file) != nullptr) {
        if (strncmp(line, "VmPeak:", 6) == 0) {
            result = parse_line(line);
            break;
        }
    }
    fclose(file);
    return result;
}
