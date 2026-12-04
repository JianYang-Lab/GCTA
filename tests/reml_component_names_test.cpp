#include "analysis/reml/REMLComponentNames.h"

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool expect_names(const std::vector<std::string>& actual,
                  const std::vector<std::string>& expected,
                  const std::string& label) {
    bool ok = check(actual.size() == expected.size(),
                    label + " size is " + std::to_string(actual.size()) + ", expected " + std::to_string(expected.size()));
    const std::size_t common = std::min(actual.size(), expected.size());
    for (std::size_t i = 0; i < common; i++) {
        if (actual[i] == expected[i]) continue;
        ok = check(false, label + " entry " + std::to_string(i) + " is \"" + actual[i] + "\", expected \"" + expected[i] + "\"");
    }
    return ok;
}

struct Case {
    const char* label_;
    int grm_count_;
    int quantitative_environment_count_;
    int categorical_environment_count_;
    std::vector<std::string> variance_names_;
    std::vector<std::string> heritability_names_;
};

bool run_case(const Case& test_case) {
    std::vector<std::string> variance_names;
    std::vector<std::string> heritability_names;
    reml_component_names::append_univariate(
        variance_names, heritability_names, test_case.grm_count_,
        test_case.quantitative_environment_count_,
        test_case.categorical_environment_count_);

    bool ok = expect_names(variance_names, test_case.variance_names_,
                           std::string(test_case.label_) + " variance names");
    ok = expect_names(heritability_names, test_case.heritability_names_,
                      std::string(test_case.label_) + " heritability names") &&
         ok;

    const auto residual = std::find(heritability_names.begin(),
                                    heritability_names.end(), "V(e)");
    ok = check(residual == heritability_names.end(),
               std::string(test_case.label_) + " heritability names contain V(e)") &&
         ok;
    ok = check(heritability_names.size() + 1 == variance_names.size(),
               std::string(test_case.label_) + " heritability names do not pair with variance names") &&
         ok;
    return ok;
}

bool test_append_preserves_existing_entries() {
    std::vector<std::string> variance_names = {"existing variance"};
    std::vector<std::string> heritability_names = {"existing heritability"};
    reml_component_names::append_univariate(variance_names, heritability_names, 2,
                                            1, 1);

    const std::vector<std::string> expected_variance_names = {
        "existing variance",
        "V(G1)",
        "V(G2)",
        "V(G1xqE)",
        "V(G2xqE)",
        "V(G1xE)",
        "V(G2xE)",
        "V(e)",
    };
    const std::vector<std::string> expected_heritability_names = {
        "existing heritability",
        "V(G1)/Vp",
        "V(G2)/Vp",
        "V(G1xqE)/Vp",
        "V(G2xqE)/Vp",
        "V(G1xE)/Vp",
        "V(G2xE)/Vp",
    };
    bool ok = expect_names(variance_names, expected_variance_names,
                           "append variance names");
    ok = expect_names(heritability_names, expected_heritability_names,
                      "append heritability names") &&
         ok;
    ok = check(std::find(heritability_names.begin(), heritability_names.end(),
                         "V(e)") == heritability_names.end(),
               "append heritability names contain V(e)") &&
         ok;
    return ok;
}

struct BivariateCase {
    const char* label_;
    int grm_count_;
    bool residual_covariance_;
    std::vector<std::string> variance_names_;
    std::vector<std::string> heritability_names_;
};

bool run_bivariate_case(const BivariateCase& test_case) {
    std::vector<std::string> variance_names;
    std::vector<std::string> heritability_names;
    reml_component_names::append_bivariate(
        variance_names, heritability_names, test_case.grm_count_,
        test_case.residual_covariance_);

    bool ok = expect_names(variance_names, test_case.variance_names_,
                           std::string(test_case.label_) + " bivariate variance names");
    ok = expect_names(heritability_names, test_case.heritability_names_,
                      std::string(test_case.label_) + " bivariate heritability names") &&
         ok;

    const auto expected_variance_count = static_cast<std::size_t>(
        3 * test_case.grm_count_ + (test_case.residual_covariance_ ? 3 : 2));
    const std::size_t expected_heritability_count =
        static_cast<std::size_t>(2 * test_case.grm_count_);
    ok = check(variance_names.size() == expected_variance_count,
               std::string(test_case.label_) + " bivariate variance count is " + std::to_string(variance_names.size()) + ", expected " + std::to_string(expected_variance_count)) &&
         ok;
    ok = check(heritability_names.size() == expected_heritability_count,
               std::string(test_case.label_) + " bivariate heritability count is " + std::to_string(heritability_names.size()) + ", expected " + std::to_string(expected_heritability_count)) &&
         ok;
    for (const std::string& name : heritability_names) {
        ok = check(name.find("C(") == std::string::npos && name.find("V(e)") == std::string::npos,
                   std::string(test_case.label_) + " bivariate heritability name \"" + name + "\" is a covariance or residual name") &&
             ok;
    }
    return ok;
}

bool test_bivariate_append_preserves_existing_entries() {
    std::vector<std::string> variance_names = {"existing variance"};
    std::vector<std::string> heritability_names = {"existing heritability"};
    reml_component_names::append_bivariate(variance_names, heritability_names, 2,
                                           true);

    const std::vector<std::string> expected_variance_names = {
        "existing variance",
        "V(G1)_tr1",
        "V(G1)_tr2",
        "C(G1)_tr12",
        "V(G2)_tr1",
        "V(G2)_tr2",
        "C(G2)_tr12",
        "V(e)_tr1",
        "V(e)_tr2",
        "C(e)_tr12",
    };
    const std::vector<std::string> expected_heritability_names = {
        "existing heritability",
        "V(G1)/Vp_tr1",
        "V(G1)/Vp_tr2",
        "V(G2)/Vp_tr1",
        "V(G2)/Vp_tr2",
    };
    bool ok = expect_names(variance_names, expected_variance_names,
                           "bivariate append variance names");
    ok = expect_names(heritability_names, expected_heritability_names,
                      "bivariate append heritability names") &&
         ok;
    return ok;
}

bool test_bivariate_append_without_residual_covariance() {
    std::vector<std::string> variance_names = {"existing variance"};
    std::vector<std::string> heritability_names = {"existing heritability"};
    reml_component_names::append_bivariate(variance_names, heritability_names, 1,
                                           false);

    const std::vector<std::string> expected_variance_names = {
        "existing variance",
        "V(G)_tr1",
        "V(G)_tr2",
        "C(G)_tr12",
        "V(e)_tr1",
        "V(e)_tr2",
    };
    const std::vector<std::string> expected_heritability_names = {
        "existing heritability",
        "V(G)/Vp_tr1",
        "V(G)/Vp_tr2",
    };
    bool ok = expect_names(variance_names, expected_variance_names,
                           "bivariate append variance names without C(e)");
    ok = expect_names(heritability_names, expected_heritability_names,
                      "bivariate append heritability names without C(e)") &&
         ok;
    ok = check(std::find(variance_names.begin(), variance_names.end(),
                         "C(e)_tr12") == variance_names.end(),
               "bivariate append variance names contain C(e)_tr12") &&
         ok;
    return ok;
}

} // namespace

int main() {
    const std::vector<Case> cases = {
        {"zero components", 0, 0, 0, {"V(e)"}, {}},
        {"zero GRMs with environments", 0, 2, 2, {"V(e)"}, {}},
        {"one GRM", 1, 0, 0, {"V(G)", "V(e)"}, {"V(G)/Vp"}},
        {"two GRMs", 2, 0, 0, {"V(G1)", "V(G2)", "V(e)"}, {"V(G1)/Vp", "V(G2)/Vp"}},
        {"one qE factor", 1, 1, 0, {"V(G)", "V(GxqE)", "V(e)"}, {"V(G)/Vp", "V(GxqE)/Vp"}},
        {"two qE factors", 1, 2, 0, {"V(G)", "V(GxqE1)", "V(GxqE2)", "V(e)"}, {"V(G)/Vp", "V(GxqE1)/Vp", "V(GxqE2)/Vp"}},
        {"one E factor", 1, 0, 1, {"V(G)", "V(GxE)", "V(e)"}, {"V(G)/Vp", "V(GxE)/Vp"}},
        {"two E factors", 1, 0, 2, {"V(G)", "V(GxE1)", "V(GxE2)", "V(e)"}, {"V(G)/Vp", "V(GxE1)/Vp", "V(GxE2)/Vp"}},
        {"two GRMs one qE factor", 2, 1, 0, {"V(G1)", "V(G2)", "V(G1xqE)", "V(G2xqE)", "V(e)"}, {"V(G1)/Vp", "V(G2)/Vp", "V(G1xqE)/Vp", "V(G2xqE)/Vp"}},
        {"two GRMs one E factor", 2, 0, 1, {"V(G1)", "V(G2)", "V(G1xE)", "V(G2xE)", "V(e)"}, {"V(G1)/Vp", "V(G2)/Vp", "V(G1xE)/Vp", "V(G2xE)/Vp"}},
        {"two GRMs two qE factors two E factors", 2, 2, 2, {"V(G1)", "V(G2)", "V(G1xqE1)", "V(G2xqE1)", "V(G1xqE2)", "V(G2xqE2)", "V(G1xE1)", "V(G2xE1)", "V(G1xE2)", "V(G2xE2)", "V(e)"}, {"V(G1)/Vp", "V(G2)/Vp", "V(G1xqE1)/Vp", "V(G2xqE1)/Vp", "V(G1xqE2)/Vp", "V(G2xqE2)/Vp", "V(G1xE1)/Vp", "V(G2xE1)/Vp", "V(G1xE2)/Vp", "V(G2xE2)/Vp"}},
    };

    bool passed = true;
    for (const Case& test_case : cases) {
        if (!run_case(test_case)) {
            std::cerr << "REML component names case failed: "
                      << test_case.label_ << std::endl;
            passed = false;
        }
    }
    if (!test_append_preserves_existing_entries()) {
        std::cerr << "REML component names append case failed" << std::endl;
        passed = false;
    }

    const std::vector<BivariateCase> bivariate_cases = {
        {"one GRM", 1, true, {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12", "V(e)_tr1", "V(e)_tr2", "C(e)_tr12"}, {"V(G)/Vp_tr1", "V(G)/Vp_tr2"}},
        {"one GRM without C(e)", 1, false, {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12", "V(e)_tr1", "V(e)_tr2"}, {"V(G)/Vp_tr1", "V(G)/Vp_tr2"}},
        {"two GRMs", 2, true, {"V(G1)_tr1", "V(G1)_tr2", "C(G1)_tr12", "V(G2)_tr1", "V(G2)_tr2", "C(G2)_tr12", "V(e)_tr1", "V(e)_tr2", "C(e)_tr12"}, {"V(G1)/Vp_tr1", "V(G1)/Vp_tr2", "V(G2)/Vp_tr1", "V(G2)/Vp_tr2"}},
        {"two GRMs without C(e)", 2, false, {"V(G1)_tr1", "V(G1)_tr2", "C(G1)_tr12", "V(G2)_tr1", "V(G2)_tr2", "C(G2)_tr12", "V(e)_tr1", "V(e)_tr2"}, {"V(G1)/Vp_tr1", "V(G1)/Vp_tr2", "V(G2)/Vp_tr1", "V(G2)/Vp_tr2"}},
    };
    for (const BivariateCase& test_case : bivariate_cases) {
        if (!run_bivariate_case(test_case)) {
            std::cerr << "REML bivariate component names case failed: "
                      << test_case.label_ << std::endl;
            passed = false;
        }
    }
    if (!test_bivariate_append_preserves_existing_entries()) {
        std::cerr << "REML bivariate component names append case failed"
                  << std::endl;
        passed = false;
    }
    if (!test_bivariate_append_without_residual_covariance()) {
        std::cerr << "REML bivariate component names append case without "
                     "C(e) failed"
                  << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
