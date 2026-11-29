#ifndef REML_COMPONENT_NAMES_H
#define REML_COMPONENT_NAMES_H

#include <string>
#include <vector>

namespace REMLComponentNames {
    // Appends the univariate variance and heritability names in legacy order:
    // one component per GRM, then each quantitative environment factor with
    // GRM index varying fastest, then each categorical environment factor in
    // the same order, and finally V(e) in the variance names only. A suffix is
    // omitted when its count is one. Existing entries are kept.
    void appendUnivariate(std::vector<std::string> &varianceNames,
                          std::vector<std::string> &heritabilityNames,
                          int grmCount,
                          int quantitativeEnvironmentCount,
                          int categoricalEnvironmentCount);
}

#endif
