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
    bool getCommonSampleIndex(const std::vector<std::string>& sampleIDs, std::vector<uint32_t>& keep_index, std::vector<uint32_t>& covar_index);
    bool hasCovar();
    bool hasEnvir();
    bool getCovarXRaw(const std::vector<std::string>& sampleIDs, std::vector<double>& covariates, std::vector<uint32_t>& keep_index);
    bool getCovarX(const std::vector<std::string>& sampleIDs, std::vector<double>& covariates, std::vector<uint32_t>& keep_index);
    bool getEnvirX(const std::vector<std::string>& sampleIDs, std::vector<double>& covariates, std::vector<uint32_t>& keep_index);
    bool setCovarMapping(bool is_rcovar, std::vector<std::vector<std::string>>* map_order = nullptr);

    static int registerOption(std::map<std::string, std::vector<std::string>>& options_in);
    static void processMain();
    static void read_covar(std::string filename, std::vector<std::string>& sub_list, std::vector<std::vector<double>>* covar = nullptr, std::vector<std::map<std::string, int>>* labels = nullptr, std::vector<int>* keep_row_p = nullptr);

  private:
    static std::map<std::string, std::string> options;
    std::vector<std::string> sample_id;
    std::vector<std::map<std::string, int>> labels_covar;
    std::vector<std::map<std::string, int>> labels_rcovar;
    std::vector<std::vector<double>> labels_covar_mapping;
    std::vector<std::vector<double>> labels_rcovar_mapping;
    std::vector<std::vector<double>> covar;
    std::vector<std::vector<double>> qcovar;
    std::vector<std::vector<double>> rcovar;
    std::vector<std::vector<double>> envir;
};
