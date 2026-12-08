#include "infra/random_normal.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <random>
#include <sstream>
#include <string>

namespace {

std::random_device ran_device;
std::mt19937 gen(ran_device());
std::uniform_real_distribution<double> u_dis(0, 1);
int active_seed = 0;
bool has_active_seed = false;
int iset = 0;
double gset = 0.0;

bool activate_seed(int idum, bool force) {
    if (!force && has_active_seed && active_seed == idum) return false;
    // The default simulation seed is the negative of a time value; a negative
    // idum keeps the legacy random-per-process behaviour.
    const unsigned int stream_seed = idum < 0 ? ran_device() : static_cast<unsigned int>(idum);
    gen.seed(stream_seed);
    u_dis.reset();
    // A cached normal pair belongs to the previous stream.
    iset = 0;
    active_seed = idum;
    has_active_seed = true;
    return true;
}

} // namespace

int random_normal::rand_seed() {
    std::stringstream str_strm;
    str_strm << time(nullptr);
    std::string seed_str = str_strm.str();
    std::reverse(seed_str.begin(), seed_str.end());
    seed_str.erase(seed_str.begin() + 7, seed_str.end());
    return (abs(atoi(seed_str.c_str())));
}

void random_normal::seed_random_normal(int seed) {
    activate_seed(seed, true);
}

double random_normal::ran1(int& idum) {
    activate_seed(idum, false);
    return u_dis(gen);
}

double random_normal::gasdev(int& idum) {
    double fac, rsq, v1, v2;

    activate_seed(idum, false);
    if (iset == 0) {
        do {
            v1 = 2.0 * ran1(idum) - 1.0;
            v2 = 2.0 * ran1(idum) - 1.0;
            rsq = v1 * v1 + v2 * v2;
        } while (rsq >= 1.0 || rsq == 0.0);
        fac = std::sqrt(-2.0 * std::log(rsq) / rsq);
        gset = v1 * fac;
        iset = 1;
        return v2 * fac;
    }
    iset = 0;
    return gset;
}
