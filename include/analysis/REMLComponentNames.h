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

    // Appends the bivariate variance and heritability names in legacy order:
    // for each GRM V(G{s})_tr1, V(G{s})_tr2 and C(G{s})_tr12 with the
    // heritability names V(G{s})/Vp_tr1 and V(G{s})/Vp_tr2, then V(e)_tr1 and
    // V(e)_tr2 followed by C(e)_tr12 when the residual covariance is retained.
    // A suffix is omitted when the GRM count is one. Existing entries are kept.
    void appendBivariate(std::vector<std::string> &varianceNames,
                         std::vector<std::string> &heritabilityNames,
                         int grmCount,
                         bool residualCovariance);
}

#endif
