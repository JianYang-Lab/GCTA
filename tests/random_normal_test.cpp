#include "infra/random_normal.h"

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

std::vector<double> draw_gasdev(int seed, int count) {
    std::vector<double> values;
    values.reserve(static_cast<std::size_t>(count));
    for (int i = 0; i < count; i++) {
        values.push_back(random_normal::gasdev(seed));
    }
    return values;
}

std::vector<double> draw_ran1(int seed, int count) {
    std::vector<double> values;
    values.reserve(static_cast<std::size_t>(count));
    for (int i = 0; i < count; i++) {
        values.push_back(random_normal::ran1(seed));
    }
    return values;
}

} // namespace

int main() {
    const int seed = 20261208;

    // An odd number of gasdev calls leaves a cached pair behind. Seeding with
    // the same value again must discard it and restart the stream.
    const std::vector<double> first = draw_gasdev(seed, 3);
    random_normal::seed_random_normal(seed);
    const std::vector<double> repeated = draw_gasdev(seed, 3);

    if (!check(first.size() == repeated.size(),
               "gasdev sequences have different lengths")) {
        return 1;
    }
    for (std::size_t i = 0; i < first.size(); i++) {
        if (!check(first[i] == repeated[i],
                   "same seed did not reproduce gasdev draw " + std::to_string(i))) {
            return 1;
        }
    }

    // One draw after reseeding must match the first draw of the original run,
    // proving the stale cached pair was dropped rather than returned.
    random_normal::seed_random_normal(seed);
    const std::vector<double> single = draw_gasdev(seed, 1);
    if (!check(single[0] == first[0], "stale cached gasdev pair survived reseeding")) return 1;

    // ran1 shares the stream state and must restart as well.
    random_normal::seed_random_normal(seed);
    const std::vector<double> first_uniform = draw_ran1(seed, 2);
    random_normal::seed_random_normal(seed);
    const std::vector<double> repeated_uniform = draw_ran1(seed, 2);
    for (std::size_t i = 0; i < first_uniform.size(); i++) {
        if (!check(first_uniform[i] == repeated_uniform[i],
                   "same seed did not reproduce ran1 draw " + std::to_string(i))) {
            return 1;
        }
    }

    // The legacy default seed is negative and keeps the random-per-process
    // stream selection; the draws must still be usable normal deviates.
    int random_seed = -seed;
    random_normal::seed_random_normal(random_seed);
    const double random_draw = random_normal::gasdev(random_seed);
    if (!check(std::isfinite(random_draw), "negative seed produced a non-finite gasdev draw")) return 1;

    if (!check(random_normal::rand_seed() >= 0, "rand_seed returned a negative value")) return 1;
    return 0;
}
