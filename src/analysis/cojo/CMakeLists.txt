# gcta_analysis_cojo: COJO analysis and SBLUP; the workflow orchestration
# lives in gcta_workflows.

gcta_add_module(gcta_analysis_cojo SOURCES
    COJO.cpp
    SBLUP.cpp)

target_link_libraries(gcta_analysis_cojo gcta_infra gcta_stat)

add_library(gcta::analysis_cojo ALIAS gcta_analysis_cojo)
