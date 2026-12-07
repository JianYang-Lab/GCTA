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

#pragma once

// Return memory usage in KiB, or -1 when the process status is unavailable or malformed.
int get_v_mem_kb();
int get_mem_kb();

int get_vm_peak_kb();
int get_mem_peak_kb();
