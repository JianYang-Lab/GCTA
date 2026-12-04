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

#pragma once

#include <cstdint>
#include <cstdio>
#include <string>

std::string get_file_name(const std::string& path);
std::string get_path_name(const std::string& path);
// Callers must pass a directory that already ends with a separator.
std::string join_path(const std::string& dir, const std::string& path);
uint64_t get_file_byte_size(FILE* file);
void require_file_exists(std::string filename);
