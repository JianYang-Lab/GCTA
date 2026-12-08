# gcta_stat: shared statistical helpers (StatLib, Distributions,
# LinearRegression, LiabilityScale). dcdflib stays third-party and is linked
# by the module instead of by its consumers.

gcta_add_module(gcta_stat SOURCES
    Distributions.cpp
    LiabilityScale.cpp
    LinearRegression.cpp
    StatLib.cpp)

target_link_libraries(gcta_stat gcta_infra dcdflib)

add_library(gcta::stat ALIAS gcta_stat)
