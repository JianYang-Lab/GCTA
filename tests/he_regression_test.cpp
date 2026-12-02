#include "analysis/he/HEBivariate.h"
#include "analysis/he/HERegression.h"

#include <Eigen/Dense>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool checkOutput(const std::string& prefix, double tolerance) {
    std::ifstream input(prefix + ".HEreg");
    std::string section;
    bool cpIntercept = false;
    bool cpSlope = false;
    bool sdIntercept = false;
    bool sdSlope = false;
    std::string line;
    while (std::getline(input, line)) {
        if (line == "HE-CP") {
            section = "cp";
            continue;
        }
        if (line == "HE-SD") {
            section = "sd";
            continue;
        }
        std::istringstream fields(line);
        std::string name;
        double value = 0.0;
        if (!(fields >> name >> value)) continue;
        if (name == "Intercept" && section == "cp" && std::abs(value + 4.0 / 3.0) < tolerance) cpIntercept = true;
        if (name == "V(G)/Vp" && section == "cp" && std::abs(value - 2.0) < tolerance) cpSlope = true;
        if (name == "Intercept" && section == "sd" && std::abs(value + 2.5) < tolerance) sdIntercept = true;
        if (name == "V(G)/Vp" && section == "sd" && std::abs(value - 3.0) < tolerance) sdSlope = true;
    }
    return check(cpIntercept && cpSlope && sdIntercept && sdSlope,
                 "HE coefficient estimates differ from the independent OLS solution");
}

template <typename Scalar>
bool testPrecision(const std::filesystem::path& directory, const std::string& name) {
    HERegression::Vector<Scalar> phenotype(3);
    phenotype << 1.0, 2.0, 3.0;
    const std::vector<int> grmKeep{0, 1, 2};
    const HERegression::Reader reader = [values = std::vector<float>{1.0f, 0.5f, 1.0f, 0.25f, 0.75f, 1.0f},
                                         position = std::size_t(0)]() mutable {
        return values[position++];
    };
    const std::vector<HERegression::Reader> readers{reader};
    bool closed = false;
    const HERegression::Finalize closeInputs = [&closed] { closed = true; };
    const std::string prefix = (directory / name).string();
    const HERegression::Input<Scalar> input{phenotype, grmKeep, 3, readers, closeInputs, prefix};
    HERegression::run(input);
    return check(closed, "HE inputs were not closed") && checkOutput(prefix, 2e-5);
}

std::vector<float> bivariateGrm(bool second) {
    std::vector<float> values;
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j <= i; j++) {
            if (i == j) values.push_back(1.0f);
            else if (second) values.push_back(0.05f * (i + j) - 0.03f * (i - j));
            else values.push_back(0.1f * (i - j) + 0.02f * (i + j));
        }
    }
    return values;
}

bool checkBivariateOutput(const std::string& prefix) {
    std::ifstream input(prefix + ".HEreg");
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(input, line)) lines.push_back(line);
    const std::vector<std::pair<std::string, double>> expected{
        {"Intercept_tr1", 0.871429},
        {"Intercept_tr2", 0.964286},
        {"Intercept_tr12", 0.195475},
        {"V(G1)/Vp_tr1", -3.9723},
        {"V(G1)/Vp_tr2", -2.60204},
        {"C(G1)/Vp_tr12", -1.38127},
        {"V(G2)/Vp_tr1", 1.58892},
        {"V(G2)/Vp_tr2", -1.53061},
        {"C(G2)/Vp_tr12", -0.0299678},
        {"Sum of V(G)/Vp_tr1", -2.38338},
        {"Sum of V(G)/Vp_tr2", -4.13265},
        {"Sum of C(G)/Vp_tr12", -1.41124},
        {"rG1", -0.429635},
        {"Total rG", -0.449664},
    };
    for (const auto& [name, reference] : expected) {
        bool found = false;
        for (const std::string& candidate : lines) {
            if (candidate.rfind(name, 0) != 0) continue;
            found = true;
            std::istringstream fields(candidate.substr(name.size()));
            double actual = 0.0;
            if (!check(static_cast<bool>(fields >> actual), "bivariate HE estimate is missing") ||
                !check(std::abs(actual - reference) <= 5e-4 * std::max(1.0, std::abs(reference)),
                       "bivariate HE estimate differs")) return false;
            break;
        }
        if (!check(found, ("bivariate HE row is missing: " + name).c_str())) return false;
    }
    const auto nanRow = std::find_if(lines.begin(), lines.end(), [](const std::string& candidate) {
        return candidate.rfind("rG2", 0) == 0;
    });
    if (!check(nanRow != lines.end() && nanRow->find("-nan") != std::string::npos,
               "bivariate HE NaN sentinel differs")) return false;
    if (!check(std::find(lines.begin(), lines.end(), "N_tr1               6               ") != lines.end() &&
                   std::find(lines.begin(), lines.end(), "N_tr2               4               ") != lines.end(),
               "bivariate HE sample counts differ")) return false;
    return check(lines.size() >= 2 && lines[lines.size() - 1].empty() && lines[lines.size() - 2].empty(),
                 "bivariate HE final blank lines differ");
}

template <typename Scalar>
bool testBivariatePrecision(const std::filesystem::path& directory, const std::string& name) {
    HERegression::Vector<Scalar> first(6), second(4);
    first << 1.0, 2.0, 4.0, 3.0, 5.0, 6.0;
    second << 2.0, 1.0, 3.0, 5.0;
    const std::vector<int> firstKeep{0, 1, 2, 3, 4, 5};
    const std::vector<int> secondKeep{0, 2, 3, 5};
    const std::vector<float> firstGrm = bivariateGrm(false);
    const std::vector<float> secondGrm = bivariateGrm(true);
    std::size_t firstReads = 0, secondReads = 0;
    const HERegression::Reader firstReader = [&] { return firstGrm[firstReads++]; };
    const HERegression::Reader secondReader = [&] { return secondGrm[secondReads++]; };
    const std::vector<HERegression::Reader> readers{firstReader, secondReader};
    bool closed = false;
    const HERegression::Finalize closeInputs = [&closed] { closed = true; };
    const std::string prefix = (directory / (name + "_bivariate")).string();
    const HEBivariate::Input<Scalar> input{
        first,
        second,
        firstKeep,
        secondKeep,
        6,
        readers,
        closeInputs,
        prefix,
    };
    HEBivariate::run(input);
    return check(closed, "bivariate HE inputs were not closed") &&
           check(firstReads == 21 && secondReads == 21, "bivariate HE GRM read count differs") &&
           checkBivariateOutput(prefix);
}

} // namespace

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_he_regression_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = testPrecision<float>(directory, "float") && testPrecision<double>(directory, "double") &&
                        testBivariatePrecision<float>(directory, "float") && testBivariatePrecision<double>(directory, "double");
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
