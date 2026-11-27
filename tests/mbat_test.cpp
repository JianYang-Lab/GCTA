#include "analysis/MBAT.h"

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

int main() {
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
