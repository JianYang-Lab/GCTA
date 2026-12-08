/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Terminal detection and console styles for the logger.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once

#include "infra/Logger.h"

#include <map>
#include <string>

namespace infra {

// True when the standard output is attached to an interactive terminal.
// Both functions are implemented per operating system in
// src/infra/os/<os>/terminal.cpp.
bool stdout_is_terminal();

// The style prefix of each logger message type on an interactive terminal of
// this operating system: ANSI colours where the terminal interprets them,
// plain text elsewhere. Progress lines start with a carriage return so that
// they are overwritten in place.
std::map<Logger::Type, std::string> terminal_styles();

} // namespace infra
