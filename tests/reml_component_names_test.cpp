#include "analysis/REMLComponentNames.h"

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string &message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool expectNames(const std::vector<std::string> &actual,
                 const std::vector<std::string> &expected,
                 const std::string &label) {
    bool ok = check(actual.size() == expected.size(),
                    label + " size is " + std::to_string(actual.size())
                        + ", expected " + std::to_string(expected.size()));
    const std::size_t common = std::min(actual.size(), expected.size());
    for(std::size_t i = 0; i < common; i++) {
        if(actual[i] == expected[i]) continue;
        ok = check(false, label + " entry " + std::to_string(i) + " is \""
                          + actual[i] + "\", expected \"" + expected[i]
                          + "\"");
    }
    return ok;
}

struct Case {
    const char *label;
    int grmCount;
    int quantitativeEnvironmentCount;
    int categoricalEnvironmentCount;
    std::vector<std::string> varianceNames;
    std::vector<std::string> heritabilityNames;
};

bool runCase(const Case &testCase) {
    std::vector<std::string> varianceNames;
    std::vector<std::string> heritabilityNames;
    REMLComponentNames::appendUnivariate(
        varianceNames, heritabilityNames, testCase.grmCount,
        testCase.quantitativeEnvironmentCount,
        testCase.categoricalEnvironmentCount);

    bool ok = expectNames(varianceNames, testCase.varianceNames,
                          std::string(testCase.label) + " variance names");
    ok = expectNames(heritabilityNames, testCase.heritabilityNames,
                     std::string(testCase.label)
                         + " heritability names") && ok;

    const auto residual = std::find(heritabilityNames.begin(),
                                    heritabilityNames.end(), "V(e)");
    ok = check(residual == heritabilityNames.end(),
               std::string(testCase.label)
                   + " heritability names contain V(e)") && ok;
    ok = check(heritabilityNames.size() + 1 == varianceNames.size(),
               std::string(testCase.label)
                   + " heritability names do not pair with variance names")
        && ok;
    return ok;
}

bool testAppendPreservesExistingEntries() {
    std::vector<std::string> varianceNames = {"existing variance"};
    std::vector<std::string> heritabilityNames = {"existing heritability"};
    REMLComponentNames::appendUnivariate(varianceNames, heritabilityNames, 2,
                                          1, 1);

    const std::vector<std::string> expectedVarianceNames = {
        "existing variance",
        "V(G1)",
        "V(G2)",
        "V(G1xqE)",
        "V(G2xqE)",
        "V(G1xE)",
        "V(G2xE)",
        "V(e)",
    };
    const std::vector<std::string> expectedHeritabilityNames = {
        "existing heritability",
        "V(G1)/Vp",
        "V(G2)/Vp",
        "V(G1xqE)/Vp",
        "V(G2xqE)/Vp",
        "V(G1xE)/Vp",
        "V(G2xE)/Vp",
    };
    bool ok = expectNames(varianceNames, expectedVarianceNames,
                          "append variance names");
    ok = expectNames(heritabilityNames, expectedHeritabilityNames,
                     "append heritability names") && ok;
    ok = check(std::find(heritabilityNames.begin(), heritabilityNames.end(),
                         "V(e)") == heritabilityNames.end(),
               "append heritability names contain V(e)") && ok;
    return ok;
}

struct BivariateCase {
    const char *label;
    int grmCount;
    bool residualCovariance;
    std::vector<std::string> varianceNames;
    std::vector<std::string> heritabilityNames;
};

bool runBivariateCase(const BivariateCase &testCase) {
    std::vector<std::string> varianceNames;
    std::vector<std::string> heritabilityNames;
    REMLComponentNames::appendBivariate(
        varianceNames, heritabilityNames, testCase.grmCount,
        testCase.residualCovariance);

    bool ok = expectNames(varianceNames, testCase.varianceNames,
                          std::string(testCase.label)
                              + " bivariate variance names");
    ok = expectNames(heritabilityNames, testCase.heritabilityNames,
                     std::string(testCase.label)
                         + " bivariate heritability names") && ok;

    const std::size_t expectedVarianceCount = static_cast<std::size_t>(
        3 * testCase.grmCount + (testCase.residualCovariance ? 3 : 2));
    const std::size_t expectedHeritabilityCount =
        static_cast<std::size_t>(2 * testCase.grmCount);
    ok = check(varianceNames.size() == expectedVarianceCount,
               std::string(testCase.label) + " bivariate variance count is "
                   + std::to_string(varianceNames.size()) + ", expected "
                   + std::to_string(expectedVarianceCount))
        && ok;
    ok = check(heritabilityNames.size() == expectedHeritabilityCount,
               std::string(testCase.label)
                   + " bivariate heritability count is "
                   + std::to_string(heritabilityNames.size()) + ", expected "
                   + std::to_string(expectedHeritabilityCount))
        && ok;
    for(const std::string &name : heritabilityNames) {
        ok = check(name.find("C(") == std::string::npos
                       && name.find("V(e)") == std::string::npos,
                   std::string(testCase.label)
                       + " bivariate heritability name \"" + name
                       + "\" is a covariance or residual name")
            && ok;
    }
    return ok;
}

bool testBivariateAppendPreservesExistingEntries() {
    std::vector<std::string> varianceNames = {"existing variance"};
    std::vector<std::string> heritabilityNames = {"existing heritability"};
    REMLComponentNames::appendBivariate(varianceNames, heritabilityNames, 2,
                                        true);

    const std::vector<std::string> expectedVarianceNames = {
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
    const std::vector<std::string> expectedHeritabilityNames = {
        "existing heritability",
        "V(G1)/Vp_tr1",
        "V(G1)/Vp_tr2",
        "V(G2)/Vp_tr1",
        "V(G2)/Vp_tr2",
    };
    bool ok = expectNames(varianceNames, expectedVarianceNames,
                          "bivariate append variance names");
    ok = expectNames(heritabilityNames, expectedHeritabilityNames,
                     "bivariate append heritability names") && ok;
    return ok;
}

bool testBivariateAppendWithoutResidualCovariance() {
    std::vector<std::string> varianceNames = {"existing variance"};
    std::vector<std::string> heritabilityNames = {"existing heritability"};
    REMLComponentNames::appendBivariate(varianceNames, heritabilityNames, 1,
                                        false);

    const std::vector<std::string> expectedVarianceNames = {
        "existing variance",
        "V(G)_tr1",
        "V(G)_tr2",
        "C(G)_tr12",
        "V(e)_tr1",
        "V(e)_tr2",
    };
    const std::vector<std::string> expectedHeritabilityNames = {
        "existing heritability",
        "V(G)/Vp_tr1",
        "V(G)/Vp_tr2",
    };
    bool ok = expectNames(varianceNames, expectedVarianceNames,
                          "bivariate append variance names without C(e)");
    ok = expectNames(heritabilityNames, expectedHeritabilityNames,
                     "bivariate append heritability names without C(e)")
        && ok;
    ok = check(std::find(varianceNames.begin(), varianceNames.end(),
                         "C(e)_tr12") == varianceNames.end(),
               "bivariate append variance names contain C(e)_tr12") && ok;
    return ok;
}

}

int main() {
    const std::vector<Case> cases = {
        {"zero components", 0, 0, 0, {"V(e)"}, {}},
        {"zero GRMs with environments", 0, 2, 2, {"V(e)"}, {}},
        {"one GRM", 1, 0, 0, {"V(G)", "V(e)"}, {"V(G)/Vp"}},
        {"two GRMs", 2, 0, 0, {"V(G1)", "V(G2)", "V(e)"},
         {"V(G1)/Vp", "V(G2)/Vp"}},
        {"one qE factor", 1, 1, 0, {"V(G)", "V(GxqE)", "V(e)"},
         {"V(G)/Vp", "V(GxqE)/Vp"}},
        {"two qE factors", 1, 2, 0,
         {"V(G)", "V(GxqE1)", "V(GxqE2)", "V(e)"},
         {"V(G)/Vp", "V(GxqE1)/Vp", "V(GxqE2)/Vp"}},
        {"one E factor", 1, 0, 1, {"V(G)", "V(GxE)", "V(e)"},
         {"V(G)/Vp", "V(GxE)/Vp"}},
        {"two E factors", 1, 0, 2,
         {"V(G)", "V(GxE1)", "V(GxE2)", "V(e)"},
         {"V(G)/Vp", "V(GxE1)/Vp", "V(GxE2)/Vp"}},
        {"two GRMs one qE factor", 2, 1, 0,
         {"V(G1)", "V(G2)", "V(G1xqE)", "V(G2xqE)", "V(e)"},
         {"V(G1)/Vp", "V(G2)/Vp", "V(G1xqE)/Vp", "V(G2xqE)/Vp"}},
        {"two GRMs one E factor", 2, 0, 1,
         {"V(G1)", "V(G2)", "V(G1xE)", "V(G2xE)", "V(e)"},
         {"V(G1)/Vp", "V(G2)/Vp", "V(G1xE)/Vp", "V(G2xE)/Vp"}},
        {"two GRMs two qE factors two E factors", 2, 2, 2,
         {"V(G1)", "V(G2)", "V(G1xqE1)", "V(G2xqE1)", "V(G1xqE2)",
          "V(G2xqE2)", "V(G1xE1)", "V(G2xE1)", "V(G1xE2)", "V(G2xE2)",
          "V(e)"},
         {"V(G1)/Vp", "V(G2)/Vp", "V(G1xqE1)/Vp", "V(G2xqE1)/Vp",
          "V(G1xqE2)/Vp", "V(G2xqE2)/Vp", "V(G1xE1)/Vp", "V(G2xE1)/Vp",
          "V(G1xE2)/Vp", "V(G2xE2)/Vp"}},
    };

    bool passed = true;
    for(const Case &testCase : cases) {
        if(!runCase(testCase)) {
            std::cerr << "REML component names case failed: "
                      << testCase.label << std::endl;
            passed = false;
        }
    }
    if(!testAppendPreservesExistingEntries()) {
        std::cerr << "REML component names append case failed" << std::endl;
        passed = false;
    }

    const std::vector<BivariateCase> bivariateCases = {
        {"one GRM", 1, true,
         {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12", "V(e)_tr1", "V(e)_tr2",
          "C(e)_tr12"},
         {"V(G)/Vp_tr1", "V(G)/Vp_tr2"}},
        {"one GRM without C(e)", 1, false,
         {"V(G)_tr1", "V(G)_tr2", "C(G)_tr12", "V(e)_tr1", "V(e)_tr2"},
         {"V(G)/Vp_tr1", "V(G)/Vp_tr2"}},
        {"two GRMs", 2, true,
         {"V(G1)_tr1", "V(G1)_tr2", "C(G1)_tr12", "V(G2)_tr1", "V(G2)_tr2",
          "C(G2)_tr12", "V(e)_tr1", "V(e)_tr2", "C(e)_tr12"},
         {"V(G1)/Vp_tr1", "V(G1)/Vp_tr2", "V(G2)/Vp_tr1", "V(G2)/Vp_tr2"}},
        {"two GRMs without C(e)", 2, false,
         {"V(G1)_tr1", "V(G1)_tr2", "C(G1)_tr12", "V(G2)_tr1", "V(G2)_tr2",
          "C(G2)_tr12", "V(e)_tr1", "V(e)_tr2"},
         {"V(G1)/Vp_tr1", "V(G1)/Vp_tr2", "V(G2)/Vp_tr1", "V(G2)/Vp_tr2"}},
    };
    for(const BivariateCase &testCase : bivariateCases) {
        if(!runBivariateCase(testCase)) {
            std::cerr << "REML bivariate component names case failed: "
                      << testCase.label << std::endl;
            passed = false;
        }
    }
    if(!testBivariateAppendPreservesExistingEntries()) {
        std::cerr << "REML bivariate component names append case failed"
                  << std::endl;
        passed = false;
    }
    if(!testBivariateAppendWithoutResidualCovariance()) {
        std::cerr << "REML bivariate component names append case without "
                     "C(e) failed"
                  << std::endl;
        passed = false;
    }
    return passed ? 0 : 1;
}
