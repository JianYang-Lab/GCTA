#include "analysis/reml/REMLCaseControl.h"

#include "analysis/stat/StatLib.h"

#include "infra/Logger.h"

#include <Eigen/Dense>

#include <algorithm>
#include <ostream>
#include <vector>

template <typename Scalar>
bool REMLCaseControl::classify(
    const Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& phenotype, bool bivariate,
    double& caseProportion) {
    const auto numIndi = static_cast<int>(phenotype.size());
    double case_num = 0.0;
    std::vector<double> value(numIndi);
    for (int i = 0; i < numIndi; i++) value[i] = phenotype(i);
    std::stable_sort(value.begin(), value.end());
    value.erase(std::unique(value.begin(), value.end()), value.end());
    if (value.size() == 2) {
        if (StatLib::nearlyEqual(value[0], 0.0) && StatLib::nearlyEqual(value[1], 1.0)) {
            case_num = phenotype.sum();
        } else if (StatLib::nearlyEqual(value[0], 1.0) && StatLib::nearlyEqual(value[1], 2.0)) {
            case_num = phenotype.sum() - numIndi;
        }
        if (!bivariate) {
            LOGGER << "Assuming a disease phenotype for a case-control study: ";
        }
        LOGGER << (int)case_num << " cases and " << (int)(numIndi - case_num)
               << " controls ";
        caseProportion = case_num / (double)numIndi;
        return true;
    } else if (value.size() < 2) {
        LOGGER << "Only " << value.size()
               << " type(s) of phenotype values observed: ";
        for (int i = 0; i < static_cast<int>(value.size()); i++) {
            LOGGER << value[i] << "\t";
        }
        LOGGER << std::endl;
        LOGGER.e(0, "invalid phenotype. Please check the phenotype file.");
    }
    return false;
}

template bool REMLCaseControl::classify<float>(
    const Eigen::Matrix<float, Eigen::Dynamic, 1>&, bool, double&);
template bool REMLCaseControl::classify<double>(
    const Eigen::Matrix<double, Eigen::Dynamic, 1>&, bool, double&);
