# gcta_analysis_simulation: GWAS trait simulation.

gcta_add_module(gcta_analysis_simulation SOURCES
    GWASSimulation.cpp)

target_link_libraries(gcta_analysis_simulation gcta_infra gcta_stat)

add_library(gcta::analysis_simulation ALIAS gcta_analysis_simulation)
