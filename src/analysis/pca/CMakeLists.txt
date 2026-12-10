# gcta_analysis_pca: PC adjustment, loadings and projection helpers.

gcta_add_module(gcta_analysis_pca SOURCES
    PCA.cpp
    PCAdjust.cpp
    PCALoading.cpp
    ProjectLoading.cpp)

target_link_libraries(gcta_analysis_pca gcta_infra gcta_stat gcta_linalg)

add_library(gcta::analysis_pca ALIAS gcta_analysis_pca)
