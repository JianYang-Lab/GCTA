# gcta_analysis_mlma: mixed-model association and its genotype/GRM views;
# the LOCO and workflow orchestration reach it through gcta_workflows.

gcta_add_module(gcta_analysis_mlma SOURCES
    MLMA.cpp
    MLMAGenotype.cpp
    MLMAGrm.cpp
    MLMALOCO.cpp)

target_link_libraries(gcta_analysis_mlma gcta_linalg gcta_infra gcta_stat)

add_library(gcta::analysis_mlma ALIAS gcta_analysis_mlma)
