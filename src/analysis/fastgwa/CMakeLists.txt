# gcta_analysis_fastgwa: the family-based FastFAM analysis and the shared
# linear regression. FastFAM reaches the HE, GRM and fastbat (SPA) modules
# and reads data through geno and the option file.

gcta_add_module(gcta_analysis_fastgwa SOURCES
    FastFAM.cpp
    LinearRegression.cpp)

target_link_libraries(gcta_analysis_fastgwa
    gcta_analysis_fastbat gcta_analysis_grm gcta_analysis_he
    geno optionfile
    gcta_data gcta_infra gcta_stat)

add_library(gcta::analysis_fastgwa ALIAS gcta_analysis_fastgwa)
