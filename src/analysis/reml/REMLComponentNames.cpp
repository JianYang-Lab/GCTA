#include "analysis/reml/REMLComponentNames.h"

#include <string>
#include <vector>

namespace {

std::string component_suffix(int index, int count) {
    return count == 1 ? std::string() : std::to_string(index + 1);
}

void append_genetic(std::vector<std::string>& variance_names,
                    std::vector<std::string>& heritability_names,
                    const std::string& name) {
    variance_names.push_back(name);
    heritability_names.push_back(name + "/Vp");
}

} // namespace

void reml_component_names::append_univariate(
    std::vector<std::string>& variance_names,
    std::vector<std::string>& heritability_names, int grm_count,
    int quantitative_environment_count, int categorical_environment_count) {
    for (int i = 0; i < grm_count; i++) {
        append_genetic(variance_names, heritability_names,
                       "V(G" + component_suffix(i, grm_count) + ")");
    }
    for (int j = 0; j < quantitative_environment_count; j++) {
        for (int i = 0; i < grm_count; i++) {
            append_genetic(variance_names, heritability_names,
                           "V(G" + component_suffix(i, grm_count) + "xqE" + component_suffix(j, quantitative_environment_count) + ")");
        }
    }
    for (int j = 0; j < categorical_environment_count; j++) {
        for (int i = 0; i < grm_count; i++) {
            append_genetic(variance_names, heritability_names,
                           "V(G" + component_suffix(i, grm_count) + "xE" + component_suffix(j, categorical_environment_count) + ")");
        }
    }
    variance_names.emplace_back("V(e)");
}

void reml_component_names::append_bivariate(
    std::vector<std::string>& variance_names,
    std::vector<std::string>& heritability_names, int grm_count,
    bool residual_covariance) {
    for (int i = 0; i < grm_count; i++) {
        const std::string genetic = "G" + component_suffix(i, grm_count);
        variance_names.push_back("V(" + genetic + ")_tr1");
        variance_names.push_back("V(" + genetic + ")_tr2");
        variance_names.push_back("C(" + genetic + ")_tr12");
        heritability_names.push_back("V(" + genetic + ")/Vp_tr1");
        heritability_names.push_back("V(" + genetic + ")/Vp_tr2");
    }
    variance_names.emplace_back("V(e)_tr1");
    variance_names.emplace_back("V(e)_tr2");
    if (residual_covariance) variance_names.emplace_back("C(e)_tr12");
}
