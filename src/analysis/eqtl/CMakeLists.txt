# gcta_analysis_eqtl: expression input, ERM and eCOJO. ERM reads
# relationship files through the GRM module's RelationshipIO.

gcta_add_module(gcta_analysis_eqtl SOURCES
    ECOJO.cpp
    ERM.cpp
    ExpressionData.cpp)

target_link_libraries(gcta_analysis_eqtl gcta_analysis_grm gcta_infra gcta_stat)

add_library(gcta::analysis_eqtl ALIAS gcta_analysis_eqtl)
