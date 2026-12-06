# Analysis families: one non-workflow module per family plus the shared
# workflow orchestration module. Each family file defines
# gcta_analysis_<family> with an explicit source list; *Workflow.cpp sources
# live in their family directories but compile into gcta_workflows, defined
# here with its cross-family list.

gcta_add_module(gcta_workflows SOURCES
    cojo/COJOWorkflow.cpp
    fastbat/MBATWorkflow.cpp
    fastbat/SBATWorkflow.cpp
    grm/GRMConstructionWorkflow.cpp
    grm/GRMWorkflow.cpp
    ld/LDWorkflow.cpp
    mlma/MLMAWorkflow.cpp
    pca/PCAdjustWorkflow.cpp
    pca/PCProjectWorkflow.cpp
    population/PopulationWorkflow.cpp
    reml/BivariateREMLWorkflow.cpp
    reml/SNPBLUPWorkflow.cpp
    reml/UnivariateREMLWorkflow.cpp
    simulation/GWASSimulationWorkflow.cpp)

target_link_libraries(gcta_workflows
    gcta_analysis_cojo gcta_analysis_fastbat gcta_analysis_grm gcta_analysis_ld
    gcta_analysis_mlma gcta_analysis_pca gcta_analysis_population gcta_analysis_reml
    gcta_analysis_simulation
    genotypedata genotypegrm genotypemkl genotypesummary
    gcta_data gcta_stat gcta_infra)

add_library(gcta::workflows ALIAS gcta_workflows)

add_subdirectory(stat)
add_subdirectory(cojo)
add_subdirectory(eqtl)
add_subdirectory(fastbat)
add_subdirectory(fastgwa)
add_subdirectory(grm)
add_subdirectory(he)
add_subdirectory(ld)
add_subdirectory(mendelian_randomization)
add_subdirectory(mlma)
add_subdirectory(pca)
add_subdirectory(population)
add_subdirectory(reml)
add_subdirectory(simulation)
