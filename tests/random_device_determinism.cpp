// Test-only libstdc++ interposition for reproducible old/new simulation comparisons.
extern "C" unsigned int _ZNSt13random_device9_M_getvalEv(void *) {
    return 123456789u;
}
