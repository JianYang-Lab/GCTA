# gcta_analysis_grm: GRM construction, manipulation, conversion, merging,
# sparse GRM input and relationship I/O. GRMBuilder calls the linalg GEMM/
# SYRK selection points declared in the operator headers, so the module
# records its Operator frontend dependency with gcta_linalg. The CPU
# backend is not linked here: backend selection belongs to the final
# application graph, not to individual analysis libraries — gcta_cli
# carries gcta_linalg_cpu and the gcta64 composition resolves the
# link-time choice.
#
# GCTA_GRM_SYRK is a build-time choice of the GRM builder alone: the
# definition is PRIVATE to this module and GRMBuilder.cpp is its sole user,
# so no other target, legacy or typed, sees it.

gcta_add_module(gcta_analysis_grm SOURCES
    DenseGRM.cpp
    GRMAlignment.cpp
    GRMBuilder.cpp
    GRMConversion.cpp
    GRM.cpp
    GRMManipulation.cpp
    GRMMerge.cpp
    GRMPruning.cpp
    RelationshipIO.cpp
    SparseGRM.cpp)

target_compile_definitions(gcta_analysis_grm PRIVATE $<$<BOOL:${GCTA_GRM_SYRK}>:GCTA_GRM_SYRK>)

target_link_libraries(gcta_analysis_grm geno optionfile gcta_data gcta_infra zlib gcta_linalg)

add_library(gcta::analysis_grm ALIAS gcta_analysis_grm)
