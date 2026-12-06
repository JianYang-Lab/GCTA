# Unit tests: single-source executables registered through gcta_add_unit_test
# plus the thread-count and edge variants. Included from tests/CMakeLists.txt;
# unit registration order relative to the regression groups carries no
# behavior, so the groups are kept whole.

gcta_add_unit_test(data.association_summary association_summary_test
    LIBRARIES associationsummary logger)

gcta_add_unit_test(data.snp_set snp_set_test LIBRARIES snpset)

gcta_add_unit_test(async.buffer async_buffer_test LIBRARIES Threads::Threads)

gcta_add_unit_test(thread.pool thread_pool_test LIBRARIES threadpool Threads::Threads)

gcta_add_unit_test(thread.pool_edges thread_pool_edges_test LIBRARIES threadpool Threads::Threads)

gcta_add_unit_test(geno.lifecycle geno_lifecycle_test
    LIBRARIES geno Pgenlib sqlite3 libzstd Threads::Threads zlib OpenMP::OpenMP_CXX
        ${CMAKE_DL_LIBS}
    ARGS "${GCTA_TEST_DATA}/gcta_legacy/toy")

gcta_add_unit_test(bgen.payload bgen_payload_test LIBRARIES bgenvariant)

gcta_add_unit_test(analysis.he he_test LIBRARIES he MATH)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    add_test(NAME analysis.he.perturbed COMMAND he_test)
    set_tests_properties(analysis.he.perturbed PROPERTIES

        LABELS "unit" TIMEOUT 120 ENVIRONMENT "MALLOC_PERTURB_=165")
endif()

gcta_add_unit_test(analysis.spa spa_test LIBRARIES spa MATH)

gcta_add_unit_test(analysis.sparse_grm sparse_grm_test LIBRARIES sparsegrm)

gcta_add_unit_test(analysis.grm_modules grm_modules_test
    LIBRARIES projectloading grmpruning grmmerge grmmanipulation logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.snp_blup snp_blup_test
    LIBRARIES snpblup remlsamplelayout logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.gwas_simulation gwas_simulation_test
    LIBRARIES gwassimulation logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.ld_score ld_score_test
    LIBRARIES ldmultiscore ldscore logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.ld_region ld_region_test
    LIBRARIES ldregion ldscore logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.ld_max ld_max_test
    LIBRARIES ldmax logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.ld_pruning_legacy ld_pruning_legacy_test
    LIBRARIES ldpruning logger
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.within_family_reml within_family_reml_test
    LIBRARIES withinfamilyreml logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.reml_bending reml_bending_test LIBRARIES remlbending MATH)

gcta_add_unit_test(analysis.reml_bending_components reml_bending_components_test
    LIBRARIES remlbending
    MATH)

gcta_add_unit_test(analysis.reml_component_names reml_component_names_test
    LIBRARIES remlcomponentnames)

gcta_add_unit_test(analysis.reml_inversion reml_inversion_test
    LIBRARIES remlinversion remlbending logger Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.bivariate_reml bivariate_reml_test
    LIBRARIES bivariatereml logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.bivariate_reml.threads COMMAND bivariate_reml_test)
set_tests_properties(analysis.bivariate_reml.threads PROPERTIES

    LABELS "unit" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4")

gcta_add_unit_test(analysis.reml_summary reml_summary_test LIBRARIES remlsummary Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_report reml_report_test
    LIBRARIES remlreport logger Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_design reml_design_test
    LIBRARIES remldesign logger Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_environment reml_environment_test
    LIBRARIES remlenvironment remldesign logger Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_input reml_input_test LIBRARIES remlinput logger)

gcta_add_unit_test(analysis.reml_case_control reml_case_control_test
    LIBRARIES remlcasecontrol logger Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_sample_layout reml_sample_layout_test
    LIBRARIES remlsamplelayout Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_bivariate_layout reml_bivariate_layout_test
    LIBRARIES remlsamplelayout logger Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_residual reml_residual_test LIBRARIES remlresidual Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_diagonal reml_diagonal_test
    LIBRARIES remldiagonal logger Eigen3::Eigen
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.reml_diagonal.threads COMMAND reml_diagonal_test)
set_tests_properties(analysis.reml_diagonal.threads PROPERTIES

    LABELS "unit" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4")

gcta_add_unit_test(analysis.reml_prediction reml_prediction_test
    LIBRARIES remlprediction Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.reml_prediction_io reml_prediction_io_test
    LIBRARIES remlprediction logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.reml_reduced_model reml_reduced_model_test
    LIBRARIES remlreducedmodel Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.reml_analysis reml_analysis_test
    LIBRARIES remlanalysis distributions logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.reml_component_selection reml_component_selection_test
    LIBRARIES remlreducedmodel logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.reml_fixed_correlation reml_fixed_correlation_test
    LIBRARIES remlfixedcorrelation remloptimizer bivariatereml logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.liability_scale liability_scale_test
    LIBRARIES liabilityscale Boost::math)

gcta_add_unit_test(analysis.reml_information reml_information_test
    LIBRARIES remlinformation logger Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_updates reml_updates_test
    LIBRARIES remlupdates remlinformation Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_initialization reml_initialization_test
    LIBRARIES remlinitialization logger Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_constraints reml_constraints_test
    LIBRARIES remlconstraints Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_optimizer reml_optimizer_test
    LIBRARIES remloptimizer remlconstraints remlinformation remlinversion remlupdates
        withinfamilyreml logger Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.he_regression he_regression_test
    LIBRARIES hebivariate heregression logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.he_bivariate_layout he_bivariate_layout_test
    LIBRARIES hebivariate heregression logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.he_grm_input he_grm_input_test
    LIBRARIES heregression logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.mlma mlma_test
    LIBRARIES mlma grmalignment logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.mlma_lu mlma_lu_test
    LIBRARIES mlma logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.mlma_genotype mlma_genotype_test
    LIBRARIES mlmagenotype logger
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.mlma_genotype.threads COMMAND mlma_genotype_test)
set_tests_properties(analysis.mlma_genotype.threads PROPERTIES

    LABELS "unit" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4")

gcta_add_unit_test(analysis.mlma_grm mlma_grm_test
    LIBRARIES mlmagrm logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.mlma_grm.threads COMMAND mlma_grm_test)
set_tests_properties(analysis.mlma_grm.threads PROPERTIES

    LABELS "unit" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4")

gcta_add_unit_test(analysis.mlma_loco mlma_loco_test
    LIBRARIES mlmaloco mlma logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.grm_alignment_matrix grm_alignment_matrix_test
    LIBRARIES grmalignment logger Eigen3::Eigen
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.grm_alignment_matrix.threads COMMAND grm_alignment_matrix_test)
set_tests_properties(analysis.grm_alignment_matrix.threads PROPERTIES

    LABELS "unit" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4")

gcta_add_unit_test(analysis.cojo cojo_test
    LIBRARIES cojo logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.pc_adjust pc_adjust_test
    LIBRARIES pcadjust statlib Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.pca_loading pca_loading_test
    LIBRARIES pcaloading logger Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.sblup sblup_test
    LIBRARIES sblup logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.mbat mbat_test
    LIBRARIES mbat logger
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.sbat sbat_test
    LIBRARIES sbat logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.population population_test LIBRARIES population)

gcta_add_unit_test(analysis.dosage_map dosage_map_test LIBRARIES dosagemap logger MATH)

gcta_add_unit_test(analysis.id_list id_list_test LIBRARIES idlist)

gcta_add_unit_test(analysis.fam_file fam_file_test LIBRARIES famfile)

gcta_add_unit_test(analysis.bim_file bim_file_test LIBRARIES bimfile)

gcta_add_unit_test(analysis.bed_file bed_file_test LIBRARIES bedfile)

gcta_add_unit_test(analysis.genotype_vector genotype_vector_test
    LIBRARIES genotypevector Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.genotype_matrix genotype_matrix_test
    LIBRARIES genotypematrix Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.snp_filter snp_filter_test LIBRARIES snpfilter)

gcta_add_unit_test(analysis.annotation_file annotation_file_test LIBRARIES annotationfile logger)

gcta_add_unit_test(analysis.multi_file_merge multi_file_merge_test LIBRARIES multifilemerge)

gcta_add_unit_test(analysis.summary_file summary_file_test LIBRARIES summaryfile logger MATH)

gcta_add_unit_test(analysis.summary_data summary_data_test
    LIBRARIES summarydata zlib Eigen3::Eigen
    MATH)

gcta_add_unit_test(infra.system_info system_info_test LIBRARIES system_info)

gcta_add_unit_test(infra.file_utils file_utils_test LIBRARIES file_utils optionfile)

gcta_add_unit_test(infra.string_utils string_utils_test LIBRARIES string_utils)

gcta_add_unit_test(infra.vector_utils vector_utils_test LIBRARIES vector_utils idmap)

gcta_add_unit_test(infra.memory_info memory_info_test LIBRARIES memory_info)

gcta_add_unit_test(cli.cojo_cli cojo_cli_test LIBRARIES cojocli)

gcta_add_unit_test(cli.data_cli data_cli_test LIBRARIES datacli)

gcta_add_unit_test(cli.grm_cli grm_cli_test LIBRARIES grmcli)

gcta_add_unit_test(cli.grm_input_cli grm_input_cli_test LIBRARIES grmcli)

gcta_add_unit_test(cli.population_cli population_cli_test LIBRARIES populationcli)

gcta_add_unit_test(cli.bat_cli bat_cli_test LIBRARIES batcli)

gcta_add_unit_test(cli.reml_cli reml_cli_test LIBRARIES remlcli)

gcta_add_unit_test(cli.he_cli he_cli_test LIBRARIES hecli)

gcta_add_unit_test(cli.mlma_cli mlma_cli_test LIBRARIES mlmacli)
gcta_add_unit_test(cli.mr_cli mr_cli_test LIBRARIES mrcli)
gcta_add_unit_test(cli.eqtl_cli eqtl_cli_test LIBRARIES eqtlcli)

gcta_add_unit_test(cli.fastgwa_cli fastgwa_cli_test LIBRARIES fastgwacli)

gcta_add_unit_test(cli.ld_cli ld_cli_test LIBRARIES ldcli)

gcta_add_unit_test(cli.blup_snp_cli blup_snp_cli_test LIBRARIES blupsnpcli)

gcta_add_unit_test(cli.simulation_cli simulation_cli_test LIBRARIES simulationcli)

gcta_add_unit_test(cli.hapmap_distance_cli hapmap_distance_cli_test LIBRARIES hapmapdistancecli)

gcta_add_unit_test(matrix.inverse matrix_inverse_test LIBRARIES logger Eigen3::Eigen MATH)

gcta_add_unit_test(infra.logger logger_test LIBRARIES logger)

gcta_add_unit_test(analysis.reml_optimizer_edges reml_optimizer_edges_test
    LIBRARIES remloptimizer remlconstraints remlinformation remlinversion remlupdates
        withinfamilyreml bivariatereml logger Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_report_variants reml_report_variants_test
    LIBRARIES remlreport logger Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_workflow_edges reml_workflow_edges_test
    LIBRARIES univariateremlworkflow bivariateremlworkflow logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(infra.logger_edges logger_edges_test LIBRARIES logger)

gcta_add_unit_test(cli.option_file_edges option_file_edges_test LIBRARIES optionfile logger)

add_executable(zfstream_test zfstream_test.cpp)
gcta_enable_project_warnings(zfstream_test)
target_include_directories(zfstream_test PRIVATE

    "${CMAKE_SOURCE_DIR}" ${zlib_SOURCE_DIR} ${zlib_BINARY_DIR})
target_link_libraries(zfstream_test zfstream)
add_test(NAME infra.zfstream COMMAND zfstream_test)
set_tests_properties(infra.zfstream PROPERTIES LABELS "unit" TIMEOUT 120)

add_executable(zfstream_edges_test zfstream_edges_test.cpp)
gcta_enable_project_warnings(zfstream_edges_test)
target_include_directories(zfstream_edges_test PRIVATE
    "${CMAKE_SOURCE_DIR}" ${zlib_SOURCE_DIR} ${zlib_BINARY_DIR})
target_link_libraries(zfstream_edges_test zfstream)
add_test(NAME infra.zfstream_edges COMMAND zfstream_edges_test)
set_tests_properties(infra.zfstream_edges PROPERTIES LABELS "unit" TIMEOUT 120)

gcta_add_unit_test(analysis.math_utils math_utils_test
    LIBRARIES string_utils logger dcdflib statlib distributions liabilityscale random_normal
        Eigen3::Eigen Boost::math
    MATH)

# Coverage-driven edge tests for analysis kernels and data readers.
gcta_add_unit_test(analysis.fastgwa_edges fastgwa_edges_test
    LIBRARIES linearregression distributions logger Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.grm_edges grm_edges_test
    LIBRARIES genotypegrm logger Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.marker_edges marker_edges_test
    LIBRARIES bgenpayload logger Eigen3::Eigen zlib libzstd
    MATH)

gcta_add_unit_test(analysis.mlma_loco_edges mlma_loco_edges_test
    LIBRARIES mlmaloco mlma Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.ld_max_edges ld_max_edges_test
    LIBRARIES ldmax ldscore logger Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.snp_filter_edges snp_filter_edges_test LIBRARIES snpfilter)

gcta_add_unit_test(analysis.reml_branch_edges reml_branch_edges_test
    LIBRARIES remlbending remlconstraints remldesign remlinformation remlinitialization
        remlprediction remlresidual remlsamplelayout withinfamilyreml logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(data.pheno_covar_internal pheno_covar_internal_test
    LIBRARIES covar pheno logger optionfile vector_utils statlib
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

# Compressed output must not depend on how the data is chunked or scheduled.
gcta_add_unit_test(infra.zfstream_determinism zfstream_determinism_test
    LIBRARIES zfstream Threads::Threads)

# The migrated fastGREML operator library: backend-independent solvers and the
# CPU folded product. The folded kernel parallelizes over OpenMP panels with
# disjoint output rows, so the results must not depend on the thread count.
# The environment entries stay unquoted: the helper's quoted re-expansion would
# escape the separator of a single quoted list into one variable name.
gcta_add_unit_test(linalg.batch_cg batch_cg_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1)

gcta_add_unit_test(linalg.folded_product folded_product_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1)
add_test(NAME linalg.folded_product.threads COMMAND folded_product_test)
set_tests_properties(linalg.folded_product.threads PROPERTIES
    LABELS "unit" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4;MKL_NUM_THREADS=1")

gcta_add_unit_test(linalg.covariate_projector covariate_projector_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1)

# The view/buffer plumbing and the GEMM backend: header-only storage helpers
# plus the link-time GEMM selection, registered against the CPU backend like
# the operator tests above.
gcta_add_unit_test(linalg.buffer_view buffer_view_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1)

gcta_add_unit_test(linalg.gemm gemm_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1)
add_test(NAME linalg.gemm.threads COMMAND gemm_test)
set_tests_properties(linalg.gemm.threads PROPERTIES
    LABELS "unit" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4;MKL_NUM_THREADS=1")

# The SYRK backend: the same link-time selection as GEMM. The threads variant
# runs the identical binary with four actual MKL threads: every check,
# including the bitwise thread-context self-consistency, must hold under a
# threaded BLAS configuration.
gcta_add_unit_test(linalg.syrk syrk_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1)
add_test(NAME linalg.syrk.threads COMMAND syrk_test)
set_tests_properties(linalg.syrk.threads PROPERTIES
    LABELS "unit" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4;MKL_NUM_THREADS=4")
