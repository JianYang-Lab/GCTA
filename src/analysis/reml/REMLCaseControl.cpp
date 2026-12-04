#include "analysis/reml/REMLCaseControl.h"

#include "analysis/stat/StatLib.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <algorithm>
#include <ostream>
#include <vector>

template <typename Scalar>
bool reml_case_control::classify(
    const Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& phenotype, bool bivariate,
    double& case_proportion) {
    const auto num_indi = static_cast<int>(phenotype.size());
    double case_num = 0.0;
    std::vector<double> value(num_indi);
    for (int i = 0; i < num_indi; i++) value[i] = phenotype(i);
    std::stable_sort(value.begin(), value.end());
    value.erase(std::unique(value.begin(), value.end()), value.end());
    if (value.size() == 2) {
        if (stat_lib::nearly_equal(value[0], 0.0) && stat_lib::nearly_equal(value[1], 1.0)) {
            case_num = phenotype.sum();
        } else if (stat_lib::nearly_equal(value[0], 1.0) && stat_lib::nearly_equal(value[1], 2.0)) {
            case_num = phenotype.sum() - num_indi;
        }
        if (!bivariate) {
            LOGGER << "Assuming a disease phenotype for a case-control study: ";
        }
        LOGGER << (int)case_num << " cases and " << (int)(num_indi - case_num)
               << " controls ";
        case_proportion = case_num / (double)num_indi;
        return true;
    } else if (value.size() < 2) {
        LOGGER << "Only " << value.size()
               << " type(s) of phenotype values observed: ";
        for (std::size_t i = 0; i < value.size(); i++) {
            LOGGER << value[i] << "\t";
        }
        LOGGER << std::endl;
        LOGGER.e(0, "invalid phenotype. Please check the phenotype file.");
    }
    return false;
}

template bool reml_case_control::classify<float>(
    const Eigen::Matrix<float, Eigen::Dynamic, 1>&, bool, double&);
template bool reml_case_control::classify<double>(
    const Eigen::Matrix<double, Eigen::Dynamic, 1>&, bool, double&);
