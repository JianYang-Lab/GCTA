#include "analysis/MBAT.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iostream>

namespace {

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected, double tolerance = 2e-5) {
    return std::abs(actual - expected) < tolerance * std::max(1.0, std::abs(expected));
}

}

bool testSvd() {
    Eigen::MatrixXf matrix = Eigen::MatrixXf::Zero(4, 4);
    matrix.diagonal() << 1.0, 2.0, 3.0, 4.0;
    const double proportions[] = {0.39, 0.65, 0.95};
    const int counts[] = {1, 2, 4};
    for(int test = 0; test < 3; test++) {
        int count = 0;
        Eigen::VectorXd values;
        Eigen::MatrixXd vectors;
        MBAT::svdDecomposition(matrix, proportions[test], count, values, vectors);
        if(!check(count == counts[test] && values.size() == counts[test] && vectors.cols() == counts[test],
                  "mBAT SVD selected dimensions differ") ||
           !check(vectors.rows() == 4, "mBAT SVD vector row count differs")) return false;
        for(int index = 0; index < count; index++) {
            if(!check(close(values[index], 4.0 - count + index + 1.0), "mBAT SVD eigenvalues differ")) return false;
        }
    }
    return true;
}

bool testAssociation() {
    Eigen::MatrixXf correlation(2, 2);
    correlation << 1.0f, 0.5f, 0.5f, 1.0f;
    Eigen::VectorXd zscores(2);
    zscores << 1.0, 2.0;
    const MBAT::AssociationResult both = MBAT::association(correlation, 0.9, zscores);
    if(!check(both.eigenvalueCount == 2 && close(both.chisq, 4.0) && close(both.pvalue, std::exp(-2.0)),
              "mBAT two-component association differs")) return false;
    const MBAT::AssociationResult largest = MBAT::association(correlation, 0.7, zscores);
    if(!check(largest.eigenvalueCount == 1 && close(largest.chisq, 3.0) &&
              close(largest.pvalue, std::erfc(std::sqrt(1.5))),
              "mBAT largest-component association differs")) return false;

    const MBAT::AssociationResult singleton = MBAT::singletonAssociation(1.25);
    const float projected = 1.25f;
    const float expected = projected * (1.0f / 0.9999997f) * projected;
    return check(singleton.eigenvalueCount == 1 && close(singleton.chisq, expected) &&
                 close(singleton.pvalue, std::erfc(std::sqrt(expected / 2.0f))),
                 "mBAT singleton association differs");
}

int main() {
    if(!testSvd() || !testAssociation()) return 1;
    const double first = 0.2;
    const double second = 0.1;
    const double statistic = 0.5 * (std::tan((0.5 - first) * M_PI) + std::tan((0.5 - second) * M_PI));
    if(!check(close(MBAT::combinedPvalue(first, second), 0.5 - std::atan(statistic) / M_PI),
              "mBAT combined p-value differs")) return 1;

    const double tiny = 1e-20;
    const double other = 0.25;
    const double tinyStatistic = 0.5 * (1.0 / tiny / M_PI + std::tan((0.5 - other) * M_PI));
    const double tinyExpected = tinyStatistic > 1e15 ? 1.0 / tinyStatistic / M_PI : 0.5 - std::atan(tinyStatistic) / M_PI;
    if(!check(close(MBAT::combinedPvalue(tiny, other), tinyExpected), "mBAT small-p approximation differs")) return 1;

    const double bothStatistic = 0.5 * (1.0 / tiny / M_PI + 1.0 / 1e-30 / M_PI);
    const double bothExpected = 1.0 / bothStatistic / M_PI;
    if(!check(close(MBAT::combinedPvalue(tiny, 1e-30), bothExpected), "mBAT two-small-p approximation differs")) return 1;

    const double oneStatistic = 0.5 * (std::tan((0.5 - (1.0 - 1e-16)) * M_PI) + std::tan((0.5 - second) * M_PI));
    return check(close(MBAT::combinedPvalue(1.0, second), 0.5 - std::atan(oneStatistic) / M_PI),
                 "mBAT unit-p boundary differs") ? 0 : 1;
}
