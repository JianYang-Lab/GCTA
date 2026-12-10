# gcta_analysis_ld: LD scores, pruning, region and search. LDSearch reuses
# the linear regression from gcta_stat.

gcta_add_module(gcta_analysis_ld SOURCES
    LD.cpp
    LDMax.cpp
    LDMultiScore.cpp
    LDPruning.cpp
    LDRegion.cpp
    LDScore.cpp
    LDSearch.cpp)

target_link_libraries(gcta_analysis_ld
    geno
    gcta_data gcta_infra gcta_stat gcta_linalg)

add_library(gcta::analysis_ld ALIAS gcta_analysis_ld)
