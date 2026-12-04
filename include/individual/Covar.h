/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   New implementation: holds covar information

   Developed by Zhili Zheng<zhilizheng@outlook.com>, 2017

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

class Covar {
  public:
    Covar();
    bool get_common_sample_index(const std::vector<std::string>& sample_ids, std::vector<uint32_t>& keep_index, std::vector<uint32_t>& covar_index);
    bool has_covar();
    bool has_envir();
    bool get_covar_x_raw(const std::vector<std::string>& sample_ids, std::vector<double>& covariates, std::vector<uint32_t>& keep_index);
    bool get_covar_x(const std::vector<std::string>& sample_ids, std::vector<double>& covariates, std::vector<uint32_t>& keep_index);
    bool get_envir_x(const std::vector<std::string>& sample_ids, std::vector<double>& covariates, std::vector<uint32_t>& keep_index);
    bool set_covar_mapping(bool is_rcovar, std::vector<std::vector<std::string>>* map_order = nullptr);

    static int register_option(std::map<std::string, std::vector<std::string>>& options_in);
    static void process_main();
    static void read_covar(std::string filename, std::vector<std::string>& sub_list, std::vector<std::vector<double>>* covar = nullptr, std::vector<std::map<std::string, int>>* labels = nullptr, std::vector<int>* keep_row_p = nullptr);

  private:
    static std::map<std::string, std::string> options_;
    std::vector<std::string> sample_id_;
    std::vector<std::map<std::string, int>> labels_covar_;
    std::vector<std::map<std::string, int>> labels_rcovar_;
    std::vector<std::vector<double>> labels_covar_mapping_;
    std::vector<std::vector<double>> labels_rcovar_mapping_;
    std::vector<std::vector<double>> covar_;
    std::vector<std::vector<double>> qcovar_;
    std::vector<std::vector<double>> rcovar_;
    std::vector<std::vector<double>> envir_;
};
