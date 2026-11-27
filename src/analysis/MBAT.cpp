#include "analysis/MBAT.h"

#include <cmath>

#if defined _WIN32 || defined _WIN64
#include <corecrt_math_defines.h>
#endif

double MBAT::combinedPvalue(double mbatPvalue, double fastbatPvalue) {
    double values[2] = {mbatPvalue, fastbatPvalue};
    int small[2] = {0, 0};
    for(int k = 0; k < 2; k++) {
        if(values[k] == 1.0) values[k] = 1.0 - 1e-16;
        if(values[k] < 1e-16) small[k] = 1;
    }

    double statistic = 0.0;
    const int smallCount = small[0] + small[1];
    if(smallCount == 0) {
        for(int k = 0; k < 2; k++) statistic += std::tan((0.5 - values[k]) * M_PI);
    } else if(smallCount == 1) {
        for(int k = 0; k < 2; k++) {
            if(small[k] == 0) {
                statistic = 1.0 / values[1 - k] / M_PI + std::tan((0.5 - values[k]) * M_PI);
            } else {
                statistic = 1.0 / values[k] / M_PI + std::tan((0.5 - values[1 - k]) * M_PI);
            }
        }
    } else {
        for(int k = 0; k < 2; k++) statistic += 1.0 / values[k] / M_PI;
    }
    statistic /= 2.0;

    if(statistic > 1e15) return 1.0 / statistic / M_PI;
    return 0.5 - std::atan(statistic) / M_PI;
}
