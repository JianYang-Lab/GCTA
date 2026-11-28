#include "analysis/Population.h"

#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool checkMapping(const Population::SubpopulationMapping &mapping,
                  const std::vector<std::string> &labels,
                  const std::vector<std::string> &names,
                  const char *message) {
    return check(mapping.labels == labels, message) &&
        check(mapping.names == names, message);
}

bool testNoncontiguousKeepWithUnknownIds() {
    const std::vector<std::string> familyIds{"F1", "F2", "F3", "F4"};
    const std::vector<std::string> individualIds{"I1", "I2", "I3", "I4"};
    const std::vector<int> keep{2, 0};
    const std::vector<std::string> ids{"F9:I9", "F3:I3", "F1:I1"};
    const std::vector<std::vector<std::string>> labelRows{{"ignored"}, {"gamma"}, {"alpha"}};
    return checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                        {"gamma", "alpha"}, {"alpha", "gamma"},
                        "noncontiguous keep with unknown IDs mapped incorrectly");
}

bool testDuplicateCompositeSamples() {
    const std::vector<std::string> familyIds{"F1", "F1", "F1"};
    const std::vector<std::string> individualIds{"I1", "I1", "I2"};
    const std::vector<int> keep{0, 1, 2};
    const std::vector<std::string> ids{"F1:I1", "F1:I1"};
    const std::vector<std::vector<std::string>> labelRows{{"early"}, {"late"}};
    return checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                        {"late", "", ""}, {"", "late"},
                        "duplicate composite samples did not use the first map position");
}

bool testDuplicateInputLabels() {
    const std::vector<std::string> familyIds{"F1", "F2"};
    const std::vector<std::string> individualIds{"I1", "I2"};
    const std::vector<int> keep{0, 1};
    const std::vector<std::string> ids{"F1:I1", "F2:I2", "F1:I1"};
    const std::vector<std::vector<std::string>> labelRows{{"B"}, {"A"}, {"C"}};
    return checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                        {"C", "A"}, {"A", "C"},
                        "duplicate input labels did not keep the last write");
}

bool testEmptyLabelsArePreserved() {
    const std::vector<std::string> familyIds{"F1", "F2"};
    const std::vector<std::string> individualIds{"I1", "I2"};
    const std::vector<int> keep{0, 1};
    const std::vector<std::string> ids{"F1:I1", "F2:I2"};
    const std::vector<std::vector<std::string>> labelRows{{""}, {"B"}};
    return checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                        {"", "B"}, {"", "B"},
                        "empty labels were not preserved");
}

bool testNamesAreSortedAndUnique() {
    const std::vector<std::string> familyIds{"F1", "F2", "F3"};
    const std::vector<std::string> individualIds{"I1", "I2", "I3"};
    const std::vector<int> keep{0, 1, 2};
    const std::vector<std::string> ids{"F1:I1", "F2:I2", "F3:I3"};
    const std::vector<std::vector<std::string>> labelRows{{"beta"}, {"alpha"}, {"beta"}};
    return checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                        {"beta", "alpha", "beta"}, {"alpha", "beta"},
                        "population names were not sorted and unique");
}

bool testEmptyInput() {
    const std::vector<std::string> familyIds{"F1", "F2"};
    const std::vector<std::string> individualIds{"I1", "I2"};
    const std::vector<int> keep{0, 1};
    const std::vector<std::string> ids;
    const std::vector<std::vector<std::string>> labelRows;
    if(!checkMapping(Population::mapSubpopulations(familyIds, individualIds, keep, ids, labelRows),
                     {"", ""}, {""}, "empty input IDs did not leave resized empty labels")) return false;
    const std::vector<int> emptyKeep;
    return checkMapping(Population::mapSubpopulations({}, {}, emptyKeep, ids, labelRows),
                        {}, {}, "empty samples produced labels or names");
}

}

int main() {
    if(!testNoncontiguousKeepWithUnknownIds()) return 1;
    if(!testDuplicateCompositeSamples()) return 1;
    if(!testDuplicateInputLabels()) return 1;
    if(!testEmptyLabelsArePreserved()) return 1;
    if(!testNamesAreSortedAndUnique()) return 1;
    if(!testEmptyInput()) return 1;
    return 0;
}
