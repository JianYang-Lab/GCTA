# gcta_cli: the command-line layer — option parsing, subcommand translation,
# shared loaders and the typed runners. OptionFile.cpp stays the legacy
# per-source target (optionfile) because data-, geno- and pheno-level
# consumers link it directly without pulling the CLI tree.

gcta_add_module(gcta_cli SOURCES
    BatCli.cpp
    BlupSnpCli.cpp
    CliGuard.cpp
    CojoCli.cpp
    DataCli.cpp
    EqtlCli.cpp
    FastGwaCli.cpp
    GrmCli.cpp
    HapmapDistanceCli.cpp
    HeCli.cpp
    LdCli.cpp
    MlmaCli.cpp
    MrCli.cpp
    NextCli.cpp
    NextOptions.cpp
    PopulationCli.cpp
    RemlCli.cpp
    RemlOptions.cpp
    SharedLoader.cpp
    SimulationCli.cpp
    TypedRunners.cpp)

# The gcta_linalg_cpu entry at the end carries the link-time backend
# selection through the application root: CMake places it in the computed
# closure after the analysis archives, so GRMBuilder's GEMM/SYRK symbols
# resolve while the operator layer stays the only linalg interface the
# analysis modules see.
target_link_libraries(gcta_cli
    gcta_workflows
    gcta_analysis_eqtl gcta_analysis_fastbat gcta_analysis_fastgwa gcta_analysis_grm
    gcta_analysis_he gcta_analysis_ld gcta_analysis_mendelian_randomization
    gcta_analysis_population
    geno genotypedata optionfile gcta_data gcta_infra
    gcta_linalg_cpu
    CLI11::CLI11)

add_library(gcta::cli ALIAS gcta_cli)

gcta_add_module(optionfile SOURCES OptionFile.cpp)
target_link_libraries(optionfile gcta_infra)
