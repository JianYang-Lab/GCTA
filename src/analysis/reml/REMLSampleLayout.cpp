#include "analysis/reml/REMLSampleLayout.h"

#include "infra/Logger.h"

#include <cmath>
#include <cstdlib>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

REMLSampleLayout::SampleMap REMLSampleLayout::makeSampleMap(
    const std::vector<std::string>& familyIds,
    const std::vector<std::string>& individualIds,
    const std::vector<int>& keep) {
    SampleMap samples;
    const auto sampleCount = static_cast<int>(keep.size());
    samples.ids.reserve(keep.size());
    for (int i = 0; i < sampleCount; i++) {
        const std::string id =
            familyIds[keep[i]] + ":" + individualIds[keep[i]];
        samples.ids.push_back(id);
        samples.idRows.insert(std::pair<std::string, int>(id, i));
    }
    return samples;
}

template <typename Scalar>
REMLSampleLayout::Vector<Scalar> REMLSampleLayout::fillPhenotype(
    const std::map<std::string, int>& idRows, int sampleCount,
    const std::vector<std::string>& phenotypeIDs,
    const std::vector<std::vector<std::string>>& phenotypeValues,
    int selectedTrait) {
    Vector<Scalar> phenotype = Vector<Scalar>::Zero(sampleCount);
    for (int i = 0; i < static_cast<int>(phenotypeIDs.size()); i++) {
        const std::map<std::string, int>::const_iterator iter =
            idRows.find(phenotypeIDs[i]);
        if (iter == idRows.end()) continue;
        phenotype(iter->second) = static_cast<Scalar>(
            atof(phenotypeValues[i][selectedTrait - 1].c_str()));
    }
    return phenotype;
}

template REMLSampleLayout::Vector<float> REMLSampleLayout::fillPhenotype<float>(
    const std::map<std::string, int>&, int, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);
template REMLSampleLayout::Vector<double> REMLSampleLayout::fillPhenotype<double>(
    const std::map<std::string, int>&, int, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);

template <typename Scalar>
REMLSampleLayout::Layout<Scalar> REMLSampleLayout::alignPhenotype(
    const std::vector<std::string>& familyIds,
    const std::vector<std::string>& individualIds,
    const std::vector<int>& keep,
    const std::vector<std::string>& phenotypeIDs,
    const std::vector<std::vector<std::string>>& phenotypeValues,
    int selectedTrait) {
    SampleMap samples = makeSampleMap(familyIds, individualIds, keep);
    Layout<Scalar> layout;
    layout.ids = std::move(samples.ids);
    layout.idRows = std::move(samples.idRows);
    layout.phenotype = fillPhenotype<Scalar>(
        layout.idRows, static_cast<int>(keep.size()), phenotypeIDs,
        phenotypeValues, selectedTrait);
    return layout;
}

template REMLSampleLayout::Layout<float> REMLSampleLayout::alignPhenotype<float>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<int>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);
template REMLSampleLayout::Layout<double> REMLSampleLayout::alignPhenotype<double>(
    const std::vector<std::string>&, const std::vector<std::string>&,
    const std::vector<int>&, const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int);

template <typename Scalar>
REMLSampleLayout::BivariateLayout<Scalar> REMLSampleLayout::alignBivariate(
    const std::map<std::string, int>& idRows, int keepCount,
    const std::vector<std::string>& phenotypeIDs,
    const std::vector<std::vector<std::string>>& phenotypeValues,
    int selectedTrait, int secondTrait, bool ignoreResidualCovariance) {
    BivariateLayout<Scalar> layout;
    std::vector<std::string> ystr1(keepCount), ystr2(keepCount);
    for (int i = 0; i < static_cast<int>(phenotypeIDs.size()); i++) {
        const std::map<std::string, int>::const_iterator iter =
            idRows.find(phenotypeIDs[i]);
        if (iter == idRows.end()) continue;

        const std::string& trait1 = phenotypeValues[i][selectedTrait - 1];
        const std::string& trait2 = phenotypeValues[i][secondTrait - 1];
        if (trait1 != "NA" && trait1 != "-9") layout.n1++;
        if (trait2 != "NA" && trait2 != "-9") layout.n2++;
        ystr1[iter->second] = trait1;
        ystr2[iter->second] = trait2;
    }

    layout.phenotype = Vector<Scalar>::Zero(layout.n1 + layout.n2);
    for (int i = 0, j = 0, k = 0; i < keepCount; i++) {
        bool trait1Missing = true;
        if (ystr1[i] != "NA" && ystr1[i] != "-9") {
            layout.phenotype(j) = static_cast<Scalar>(atof(ystr1[i].c_str()));
            layout.nms1.push_back(i);
            j++;
            trait1Missing = false;
        }
        bool trait2Missing = true;
        if (ystr2[i] != "NA" && ystr2[i] != "-9") {
            layout.phenotype(layout.n1 + k) =
                static_cast<Scalar>(atof(ystr2[i].c_str()));
            layout.nms2.push_back(i);
            k++;
            trait2Missing = false;
        }
        if (!trait1Missing && !trait2Missing) layout.two_tr_comm++;
    }

    const Vector<Scalar> y1_tmp = layout.phenotype.segment(0, layout.n1).array() - layout.phenotype.segment(0, layout.n1).mean();
    layout.ySsq = y1_tmp.squaredNorm() / (layout.n1 - 1.0);
    if (!(std::fabs(layout.ySsq) < 1e30)) {
        LOGGER.e(0, "the phenotypic variance for trait 1 is infinite. Please check the missing data in your phenotype file. Missing values should be represented by \"NA\" or \"-9\".");
    }
    const Vector<Scalar> y2_tmp = layout.phenotype.segment(layout.n1, layout.n2).array() - layout.phenotype.segment(layout.n1, layout.n2).mean();
    layout.y2Ssq = y2_tmp.squaredNorm() / (layout.n2 - 1.0);
    if (!(std::fabs(layout.y2Ssq) < 1e30)) {
        LOGGER.e(0, "the phenotypic variance for trait 2 is infinite. Please check the missing data in your phenotype file. Missing values should be represented by \"NA\" or \"-9\".");
    }
    LOGGER << layout.nms1.size()
           << " non-missing phenotypes for trait #1 and " << layout.nms2.size()
           << " for trait #2" << std::endl;

    layout.ignoreCe = ignoreResidualCovariance;
    if (!layout.ignoreCe) {
        if (layout.two_tr_comm == 0) {
            layout.ignoreCe = true;
            LOGGER << "Note: the residual covariance component is ignored because no individuals were measured for both traits." << std::endl;
        } else if ((double)layout.two_tr_comm / (double)keepCount < 0.1) {
            layout.ignoreCe = true;
            LOGGER << "Note: the residual covariance component is ignored because < 10% of individuals were measured for both traits." << std::endl;
        }
    }
    return layout;
}

template REMLSampleLayout::BivariateLayout<float>
REMLSampleLayout::alignBivariate<float>(
    const std::map<std::string, int>&, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int, bool);
template REMLSampleLayout::BivariateLayout<double>
REMLSampleLayout::alignBivariate<double>(
    const std::map<std::string, int>&, int,
    const std::vector<std::string>&,
    const std::vector<std::vector<std::string>>&, int, int, bool);
