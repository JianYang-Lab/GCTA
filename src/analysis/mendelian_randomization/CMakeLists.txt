# gcta_analysis_mendelian_randomization: GSMR, mtCOJO and the MR option
# helpers declared in MRAnalysis.h.

gcta_add_module(gcta_analysis_mendelian_randomization SOURCES
    GSMR.cpp
    MROptions.cpp
    MTCOJO.cpp)

target_link_libraries(gcta_analysis_mendelian_randomization
    referencedata gcta_data gcta_infra gcta_stat)

add_library(gcta::analysis_mendelian_randomization ALIAS gcta_analysis_mendelian_randomization)
