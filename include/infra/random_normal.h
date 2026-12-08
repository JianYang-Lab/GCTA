#pragma once

namespace random_normal {
int rand_seed();                   // positive value, return random seed using the system time
void seed_random_normal(int seed); // reset the stream and the cached normal pair
double ran1(int& idum);
double gasdev(int& idum);
} // namespace random_normal
