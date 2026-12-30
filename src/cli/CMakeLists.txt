# gcta_cli: the command-line layer — option parsing, subcommand translation,
# shared loaders and the typed runners. The data-level file and option helpers
# it and the data modules share live in gcta_infra's file_utils.

gcta_add_module(gcta_cli SOURCES
    AssociationRunners.cpp
    BatCli.cpp
    BlupSnpCli.cpp
    CliGuard.cpp
    CliParseUtils.cpp
    CliRuntime.cpp
    CojoCli.cpp
    DataCli.cpp
    EqtlCli.cpp
    FastGwaCli.cpp
    GeneticsRunners.cpp
    GrmCli.cpp
    HapmapDistanceCli.cpp
    HeCli.cpp
    LdCli.cpp
    RawTranslator.cpp
    MlmaCli.cpp
    MrCli.cpp
    NextCli.cpp
    NextOptions.cpp
    PopulationCli.cpp
    RemlCli.cpp
    RemlOptions.cpp
    SharedLoader.cpp
    SimulationCli.cpp
    SummaryAndDataRunners.cpp
    VarianceRunners.cpp)

# The gcta_linalg_cpu entry at the end places the CPU backend archive after
# the analysis archives on the computed link line, so GRMBuilder's GEMM/SYRK
# symbols resolve while the operator layer stays the only linalg interface the
# analysis modules see; BackendDispatch.cpp picks CPU, CUDA or Metal at run time.
target_link_libraries(gcta_cli
    gcta_workflows
    gcta_analysis_eqtl gcta_analysis_fastbat gcta_analysis_fastgwa gcta_analysis_grm
    gcta_analysis_he gcta_analysis_ld gcta_analysis_mendelian_randomization
    gcta_analysis_population
    geno genotypedata gcta_data gcta_infra
    gcta_linalg_cpu
    CLI11::CLI11 fmt::fmt-header-only)

add_library(gcta::cli ALIAS gcta_cli)
