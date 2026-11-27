#include "analysis/HERegression.h"

#include <Eigen/Dense>

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool checkOutput(const std::string &prefix, double tolerance) {
    std::ifstream input(prefix + ".HEreg");
    std::string section;
    bool cpIntercept = false;
    bool cpSlope = false;
    bool sdIntercept = false;
    bool sdSlope = false;
    std::string line;
    while(std::getline(input, line)) {
        if(line == "HE-CP") {
            section = "cp";
            continue;
        }
        if(line == "HE-SD") {
            section = "sd";
            continue;
        }
        std::istringstream fields(line);
        std::string name;
        double value = 0.0;
        if(!(fields >> name >> value)) continue;
        if(name == "Intercept" && section == "cp" && std::abs(value + 4.0 / 3.0) < tolerance) cpIntercept = true;
        if(name == "V(G)/Vp" && section == "cp" && std::abs(value - 2.0) < tolerance) cpSlope = true;
        if(name == "Intercept" && section == "sd" && std::abs(value + 2.5) < tolerance) sdIntercept = true;
        if(name == "V(G)/Vp" && section == "sd" && std::abs(value - 3.0) < tolerance) sdSlope = true;
    }
    return check(cpIntercept && cpSlope && sdIntercept && sdSlope,
                 "HE coefficient estimates differ from the independent OLS solution");
}

template<typename Scalar>
bool testPrecision(const std::filesystem::path &directory, const std::string &name) {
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

}

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
        ("gcta_he_regression_" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const bool passed = testPrecision<float>(directory, "float") && testPrecision<double>(directory, "double");
    std::filesystem::remove_all(directory);
    return passed ? 0 : 1;
}
