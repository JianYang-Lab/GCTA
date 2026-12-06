# gcta_analysis_he: Haseman-Elston regression. HEAnalysis merges GRMs and
# reads REML sample layouts, so it links the GRM and REML modules.

gcta_add_module(gcta_analysis_he SOURCES
    HE.cpp
    HEAnalysis.cpp
    HEBivariate.cpp
    HERegression.cpp)

target_link_libraries(gcta_analysis_he
    gcta_analysis_grm gcta_analysis_reml
    gcta_data gcta_infra gcta_stat)

add_library(gcta::analysis_he ALIAS gcta_analysis_he)
