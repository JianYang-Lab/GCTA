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

std::string getFileName(const std::string& path);
std::string getPathName(const std::string& path);
// Callers must pass a directory that already ends with a separator.
std::string joinPath(const std::string& dir, const std::string& path);
uint64_t getFileByteSize(FILE* file);
void requireFileExists(std::string filename);
