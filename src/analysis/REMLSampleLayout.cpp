#include "analysis/REMLSampleLayout.h"

#include <cstdlib>
#include <map>
#include <string>
#include <utility>
#include <vector>

template<typename Scalar>
REMLSampleLayout::Layout<Scalar> REMLSampleLayout::alignPhenotype(
    const std::vector<std::string> &familyIds,
    const std::vector<std::string> &individualIds,
    const std::vector<int> &keep,
    const std::vector<std::string> &phenotypeIDs,
    const std::vector<std::vector<std::string>> &phenotypeValues,
    int selectedTrait) {
    Layout<Scalar> layout;
    const int sampleCount = static_cast<int>(keep.size());
    layout.ids.reserve(keep.size());
    for(int i = 0; i < sampleCount; i++) {
        const std::string id =
            familyIds[keep[i]] + ":" + individualIds[keep[i]];
        layout.ids.push_back(id);
        layout.idRows.insert(std::pair<std::string, int>(id, i));
    }

    layout.phenotype = Vector<Scalar>::Zero(sampleCount);
    for(int i = 0; i < static_cast<int>(phenotypeIDs.size()); i++) {
        const std::map<std::string, int>::const_iterator iter =
            layout.idRows.find(phenotypeIDs[i]);
        if(iter == layout.idRows.end()) continue;
        layout.phenotype(iter->second) = static_cast<Scalar>(
            atof(phenotypeValues[i][selectedTrait - 1].c_str()));
    }
    return layout;
}

template REMLSampleLayout::Layout<float> REMLSampleLayout::alignPhenotype<float>(
    const std::vector<std::string> &, const std::vector<std::string> &,
    const std::vector<int> &, const std::vector<std::string> &,
    const std::vector<std::vector<std::string>> &, int);
template REMLSampleLayout::Layout<double> REMLSampleLayout::alignPhenotype<double>(
    const std::vector<std::string> &, const std::vector<std::string> &,
    const std::vector<int> &, const std::vector<std::string> &,
    const std::vector<std::vector<std::string>> &, int);
