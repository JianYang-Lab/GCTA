/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Process environment variables.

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

namespace infra {

// Sets a variable of the current process environment, replacing any existing
// value. Implemented per operating system in
// src/infra/os/<os>/environment.cpp.
void set_environment(const std::string& name, const std::string& value);

} // namespace infra
