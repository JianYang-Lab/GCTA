# gcta_analysis_fastbat: MBAT/SBAT with the saddlepoint approximation and
# the third-party ACAT C kernel. The workflow orchestration lives in
# gcta_workflows.

gcta_add_module(gcta_analysis_fastbat SOURCES
    acat.c
    MBAT.cpp
    SBAT.cpp
    SPA.cpp)

target_link_libraries(gcta_analysis_fastbat gcta_infra gcta_stat)

add_library(gcta::analysis_fastbat ALIAS gcta_analysis_fastbat)
