# gcta_analysis_reml: the REML optimizer, report, sample layout, SNP-BLUP
# and the within-family variant. The univariate, bivariate and SNP-BLUP
# workflow orchestration lives in gcta_workflows.

gcta_add_module(gcta_analysis_reml SOURCES
    BivariateREML.cpp
    REMLAnalysis.cpp
    REMLBending.cpp
    REMLCaseControl.cpp
    REMLComponentNames.cpp
    REMLConstraints.cpp
    REMLDesign.cpp
    REMLDiagonal.cpp
    REMLEnvironment.cpp
    REMLFixedCorrelation.cpp
    REMLInformation.cpp
    REMLInitialization.cpp
    REMLInput.cpp
    REMLInversion.cpp
    REMLOptimizer.cpp
    REMLPrediction.cpp
    REMLReducedModel.cpp
    REMLReport.cpp
    REMLResidual.cpp
    REMLSampleLayout.cpp
    REMLSummary.cpp
    REMLUpdates.cpp
    SNPBLUP.cpp
    WithinFamilyREML.cpp)

target_link_libraries(gcta_analysis_reml gcta_infra gcta_stat gcta_linalg)

add_library(gcta::analysis_reml ALIAS gcta_analysis_reml)
