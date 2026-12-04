#pragma once

#include <string>
#include <vector>

namespace reml_component_names {
// Appends the univariate variance and heritability names in legacy order:
// one component per GRM, then each quantitative environment factor with
// GRM index varying fastest, then each categorical environment factor in
// the same order, and finally V(e) in the variance names only. A suffix is
// omitted when its count is one. Existing entries are kept.
void append_univariate(std::vector<std::string>& variance_names,
                       std::vector<std::string>& heritability_names,
                       int grm_count,
                       int quantitative_environment_count,
                       int categorical_environment_count);

// Appends the bivariate variance and heritability names in legacy order:
// for each GRM V(G{s})_tr1, V(G{s})_tr2 and C(G{s})_tr12 with the
// heritability names V(G{s})/Vp_tr1 and V(G{s})/Vp_tr2, then V(e)_tr1 and
// V(e)_tr2 followed by C(e)_tr12 when the residual covariance is retained.
// A suffix is omitted when the GRM count is one. Existing entries are kept.
void append_bivariate(std::vector<std::string>& variance_names,
                      std::vector<std::string>& heritability_names,
                      int grm_count,
                      bool residual_covariance);
} // namespace reml_component_names
