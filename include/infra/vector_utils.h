/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Sorting, indexing and formatting helpers for std::vector.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once

#include <algorithm>
#include <cstdint>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

std::vector<int> membership_mask(const std::vector<std::string>& ids,
                                 const std::map<std::string, int>& index);

template <typename T>
bool has_duplicate(const std::vector<T>& values) {
    std::vector<T> sorted_values = values;
    std::sort(sorted_values.begin(), sorted_values.end());
    auto last = std::unique(sorted_values.begin(), sorted_values.end());
    return last != sorted_values.end();
}

template <typename T>
void sort_unique(std::vector<T>& values) {
    std::sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end()), values.end());
}

template <typename T>
std::vector<size_t> argsort(const std::vector<T>& values) {
    std::vector<size_t> index(values.size());
    std::iota(index.begin(), index.end(), 0);

    std::sort(index.begin(), index.end(),
              [&values](size_t item1, size_t item2) {
                  return values[item1] < values[item2];
              });

    return index;
}

template <typename T>
std::vector<size_t> argsort(const std::vector<T>& v1, const std::vector<T>& v2) {
    if (v1.size() != v2.size()) return std::vector<size_t>();

    std::vector<size_t> index(v1.size());
    std::iota(index.begin(), index.end(), 0);

    std::sort(index.begin(), index.end(),
              [&v1, &v2](size_t item1, size_t item2) {
                  if (v1[item1] < v1[item2]) {
                      return true;
                  } else if (v1[item1] == v1[item2]) {
                      return v2[item1] < v2[item2];
                  } else {
                      return false;
                  }
              });

    return index;
}

template <typename T, typename P>
void common_indices(const std::vector<T>& v1, const std::vector<T>& v2, std::vector<P>& k1, std::vector<P>& k2) {
    k1.clear();
    k2.clear();
    if (v1 == v2) {
        k1.resize(v1.size());
        std::iota(k1.begin(), k1.end(), 0);

        k2.resize(v2.size());
        std::iota(k2.begin(), k2.end(), 0);
        return;
    }
    std::vector<size_t> v1_index = argsort(v1);
    std::vector<size_t> v2_index = argsort(v2);

    std::vector<T> sorted_v1(v1.size());
    std::vector<T> sorted_v2(v2.size());
    std::transform(v1_index.begin(), v1_index.end(), sorted_v1.begin(), [&v1](size_t pos) { return v1[pos]; });
    std::transform(v2_index.begin(), v2_index.end(), sorted_v2.begin(), [&v2](size_t pos) { return v2[pos]; });

    auto v1_begin = sorted_v1.begin();

    for (uint32_t v2_ind = 0; v2_ind != v2.size(); v2_ind++) {
        T v2_temp = sorted_v2[v2_ind];
        auto v1_iter = std::lower_bound(v1_begin, sorted_v1.end(), v2_temp);

        while (v1_iter != sorted_v1.end() && (v2_temp == *v1_iter)) {
            k1.push_back(v1_index[v1_iter - sorted_v1.begin()]);
            k2.push_back(v2_index[v2_ind]);
            v1_begin = v1_iter++;
        }
    }
    // order sometimes matters
    // std::sort(k1.begin(), k1.end());
    // std::sort(k2.begin(), k2.end());
}

template <typename T, typename P>
void common_indices_sorted_first(const std::vector<T>& v1, const std::vector<T>& v2, std::vector<P>& k1, std::vector<P>& k2) {
    common_indices(v1, v2, k1, k2);
    std::vector<size_t> k1_index = argsort(k1);
    std::vector<P> k1_sorted(k1.size()), k2_sorted(k2.size());
    std::transform(k1_index.begin(), k1_index.end(), k1_sorted.begin(), [&k1](size_t pos) { return k1[pos]; });
    std::transform(k1_index.begin(), k1_index.end(), k2_sorted.begin(), [&k2](size_t pos) { return k2[pos]; });
    k1 = k1_sorted;
    k2 = k2_sorted;
}

/* Cartesian product of vector elements
 * @param elements: vector of each possible values
 * @param combines: out: combinations of these vectors;
 * @param partial_combination and col:  only for internal use, don't change these values;
 * @example
 *   #include <vector>
     vector<vector<int>> elements = {
           {0, 1, 2},
           {10, 11, 12},
           {20, 21, 22}
     };
     vector<vector<int>> combines;
     cartesian_product(elements, combines);
 * @depends vector c++11
 * @Bug report: zhili<zhilizheng@outlook.com>
 */
template <typename T>
void cartesian_product(const std::vector<std::vector<T>>& elements, std::vector<std::vector<T>>& combines, std::vector<T> partial_combination = {}, size_t col = 0) {
    size_t e_size = elements.size();
    partial_combination.resize(e_size);
    if (col < e_size) {
        for (size_t i = 0; i < elements[col].size(); i++) {
            partial_combination[col] = elements[col][i];
            cartesian_product(elements, combines, partial_combination, col + 1);
        }
    } else {
        combines.emplace_back(partial_combination);
    }
}

template <typename T>
std::string fixed_to_string(const T value, const int digits = 0) {
    std::ostringstream out;
    if (digits > 0) {
        out.precision(digits);
    }
    out << std::fixed << value;
    return out.str();
}

template <typename T>
int index_of(const std::vector<T>& vec, T element, bool& found) {
    auto it = std::find(vec.begin(), vec.end(), element);
    if (it != vec.end()) {
        found = true;
        return (it - vec.begin());
    } else {
        found = false;
        return -1;
    }
}
