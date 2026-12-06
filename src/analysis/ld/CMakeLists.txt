# gcta_analysis_ld: LD scores, pruning, region and search. LDSearch reuses
# the fastgwa linear regression.

gcta_add_module(gcta_analysis_ld SOURCES
    LD.cpp
    LDMax.cpp
    LDMultiScore.cpp
    LDPruning.cpp
    LDRegion.cpp
    LDScore.cpp
    LDSearch.cpp)

target_link_libraries(gcta_analysis_ld
    gcta_analysis_fastgwa
    geno
    gcta_data gcta_infra gcta_stat)

add_library(gcta::analysis_ld ALIAS gcta_analysis_ld)
