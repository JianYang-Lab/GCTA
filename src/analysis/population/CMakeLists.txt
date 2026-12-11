# gcta_analysis_population: Fst, PAA and IBC population statistics plus the
# genetic distance helper.

gcta_add_module(gcta_analysis_population SOURCES
    GeneticDistance.cpp
    Population.cpp)

target_link_libraries(gcta_analysis_population gcta_infra gcta_data)

add_library(gcta::analysis_population ALIAS gcta_analysis_population)
