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

#pragma once

#include <string>
#include <vector>

int splitFields(const std::string& str, std::vector<std::string>& fields,
                std::string separator = " ,\t;\n");
std::string beforeFirst(const std::string& str, const char separator);
std::string afterLast(const std::string& str, const char separator);
std::string fieldAt(const std::string& rst, int pos);
void lookupIndices(const std::vector<std::string>& first,
                   const std::vector<std::string>& second,
                   std::vector<int>& matches);
void toUpper(std::string& str);
void toLower(std::string& str);
