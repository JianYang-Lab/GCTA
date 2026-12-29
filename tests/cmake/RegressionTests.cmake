# Regression and differential tests against the legacy reference binary.
# Included from tests/CMakeLists.txt. cli.ledger.coverage stays between the
# ledger-registered regression groups: its DEPENDS list is captured from
# GCTA_LEDGER_TESTS at this exact point, so the registration order around it
# is behavior.

gcta_add_regression_test(grm.standard test_grm.py standard unit REFERENCE)
gcta_add_regression_test(grm.weighted test_grm.py weighted unit REFERENCE)
gcta_add_regression_test(grm.missing test_grm.py missing unit REFERENCE)
gcta_add_regression_test(grm.threads test_grm.py threads integration REFERENCE)
gcta_add_regression_test(grm.sparse test_grm.py sparse integration REFERENCE)
gcta_add_regression_test(grm.snp_merge test_grm.py snp_merge integration REFERENCE)
gcta_add_regression_test(grm.partitions test_grm.py partitions integration REFERENCE)
gcta_add_regression_test(grm.mgrm_write test_grm.py mgrm_write integration)
gcta_add_regression_test(error.mgrm_list test_grm.py mgrm_errors integration)
gcta_add_regression_test(grm.xchr test_grm_x.py x integration REFERENCE)
gcta_add_regression_test(grm.dominance test_grm_x.py dominance integration REFERENCE)
gcta_add_regression_test(geno.decoding test_geno.py decoding integration)
foreach(scenario IN ITEMS
    qcovar covar qcovar_covar rcovar qcovar_rcovar covar_rcovar qcovar_covar_rcovar envir
    qcovar_envir covar_envir qcovar_covar_envir rcovar_envir qcovar_rcovar_envir
    covar_rcovar_envir qcovar_covar_rcovar_envir na_filtering duplicate_ids non_numeric
    single_level single_rank_level disjoint_samples)
    gcta_add_regression_test(covar.${scenario} test_covar.py ${scenario} integration)
endforeach()
foreach(scenario IN ITEMS
    bgen_sample bgen_sample_bad_header bgen_sample_inconsistent_row fam_variations fam_short_row
    pheno_numeric_missing pheno_inconsistent_rows pheno_duplicate_ids pheno_too_few_columns
    pheno_missing_selected_column duplicate_keep_remove keep_one_column keep_missing_file
    remove_all)
    gcta_add_regression_test(pheno.${scenario} test_pheno.py ${scenario} integration)
endforeach()
gcta_add_regression_test(filter.maf test_filters.py maf integration)
gcta_add_regression_test(filter.max_maf test_filters.py max_maf integration)
gcta_add_regression_test(filter.chr test_filters.py chr integration)
gcta_add_regression_test(filter.chr_range test_filters.py chr_range integration)
gcta_add_regression_test(filter.autosome test_filters.py autosome integration)
gcta_add_regression_test(filter.autosome_num test_filters.py autosome_num integration)
gcta_add_regression_test(filter.remove test_filters.py remove integration)
gcta_add_regression_test(filter.exclude test_filters.py exclude integration)
gcta_add_regression_test(filter.combined test_filters.py combined integration)
gcta_add_regression_test(workflow.greml test_workflows.py greml integration BASELINE)
gcta_add_regression_test(workflow.pca test_workflows.py pca integration BASELINE)
gcta_add_regression_test(workflow.fastgwa_lr test_workflows.py fastgwa_lr integration BASELINE)
gcta_add_regression_test(workflow.fastgwa_lr_nofilter test_workflows.py
    fastgwa_lr_nofilter integration BASELINE)
gcta_add_regression_test(workflow.fastgwa_save_pheno test_save_pheno.py save_pheno integration)
gcta_add_regression_test(workflow.mlma test_workflows.py mlma integration BASELINE)
gcta_add_regression_test(workflow.fastgwa_exact test_workflows.py fastgwa_exact integration BASELINE)
gcta_add_regression_test(workflow.fastgwa_mlm test_workflows.py fastgwa_mlm integration BASELINE)
gcta_add_regression_test(workflow.fastgwa_glmm test_workflows.py fastgwa_glmm integration BASELINE)
gcta_add_regression_test(analysis.fastgwa_he_envir test_fastgwa_coverage.py
    he_envir_grid integration)
gcta_add_regression_test(analysis.fastgwa_rare_spa test_fastgwa_coverage.py
    rare_variant_spa integration)
gcta_add_regression_test(analysis.fastgwa_binary_diagnostics test_fastgwa_coverage.py
    binary_glmm_diagnostics integration)
gcta_add_regression_test(model.envir_sandwich test_fastgwa_coverage.py
    envir_model_sandwich integration)
gcta_add_regression_test(model.envir_nosandwich test_fastgwa_coverage.py
    envir_model_nosandwich integration)
gcta_add_regression_test(analysis.fastgwa_vg_fallback test_fastgwa_coverage.py
    nonsignificant_vg_fallback integration)
gcta_add_regression_test(analysis.fastgwa_covar_sanitation test_fastgwa_coverage.py
    covariate_sanitation integration)
gcta_add_regression_test(analysis.fastgwa_bgen_info test_fastgwa_bgen.py bgen_info integration)
gcta_add_regression_test(analysis.fastgwa_reml_detail test_fastgwa_bgen.py reml_detail integration)
gcta_add_regression_test(analysis.fastgwa_empty_grm test_fastgwa_bgen.py empty_grm integration)
gcta_add_regression_test(workflow.fastgwa_2df test_fastgwa_2df.py linear_sandwich integration)
gcta_add_regression_test(workflow.fastgwa_2df_linear_nosandwich test_fastgwa_2df.py
    linear_nosandwich integration)
gcta_add_regression_test(workflow.fastgwa_2df_mixed test_fastgwa_2df.py mixed_sandwich integration)
gcta_add_regression_test(workflow.fastgwa_2df_mixed_nosandwich test_fastgwa_2df.py mixed_nosandwich integration)
gcta_add_regression_test(workflow.mlma_loco test_workflows.py mlma_loco integration BASELINE)
gcta_add_regression_test(analysis.mlma_internal_grm test_mlma_internal_grm.py internal_grm unit)
gcta_add_regression_test(analysis.mlma_loco_oracle test_mlma_loco_oracle.py loco unit)
gcta_add_regression_test(workflow.bivar_reml test_bivar.py reml integration)
gcta_add_regression_test(workflow.hereg test_he.py output integration)
gcta_add_regression_test(error.bivar_priors test_bivar.py bad_priors integration)
gcta_add_regression_test(workflow.cojo_joint test_summary.py cojo_joint integration)
gcta_add_regression_test(workflow.fastbat test_summary.py fastbat integration)
gcta_add_regression_test(workflow.mbat test_summary.py mbat integration)
gcta_add_regression_test(workflow.gsmr test_gsmr.py output integration)
gcta_add_regression_test(workflow.gsmr_compressed_flip test_gsmr.py compressed_flip integration)
gcta_add_regression_test(workflow.gsmr_multi_trait test_gsmr.py multi_trait integration)
gcta_add_regression_test(workflow.gsmr_correlated test_gsmr.py correlated integration)
gcta_add_regression_test(workflow.gsmr_heidi test_gsmr.py heidi integration)
gcta_add_regression_test(workflow.gsmr_overlap_ldsc test_gsmr.py overlap_ldsc integration)
gcta_add_regression_test(workflow.gsmr_overlap_correlation test_gsmr.py
    overlap_correlation integration)
gcta_add_regression_test(error.gsmr_overlap_invalid test_gsmr.py invalid_overlap integration)
gcta_add_regression_test(workflow.mtcojo test_mtcojo.py output integration)
gcta_add_regression_test(workflow.mtcojo_compressed_flip test_mtcojo.py compressed_flip integration)
gcta_add_regression_test(workflow.mtcojo_internal_bxy test_mtcojo.py internal_bxy integration)
gcta_add_regression_test(error.mtcojo_missing_ld test_mtcojo.py missing_ld integration)
gcta_add_regression_test(workflow.mtcojo_beta_heidi test_mtcojo.py beta_heidi_global integration)
gcta_add_regression_test(workflow.mtcojo_beta_shortfall test_mtcojo.py
    beta_heidi_shortfall integration)
gcta_add_regression_test(workflow.mtcojo_multi_covar test_mtcojo.py
    multi_covar_external_bxy integration)
gcta_add_regression_test(workflow.mtcojo_compressed_ld test_mtcojo.py compressed_ld integration)
gcta_add_regression_test(workflow.mtcojo_qc_badsnps test_mtcojo.py qc_badsnps integration)
gcta_add_regression_test(workflow.mtcojo_reference_index_zero test_mtcojo.py reference_index_zero integration)
gcta_add_regression_test(error.mtcojo_freq_overflow test_mtcojo.py freq_overflow_error integration)
gcta_add_regression_test(workflow.mtcojo_clump_prune test_mtcojo.py clump_ld_prune integration)
gcta_add_regression_test(workflow.erm_std test_expression.py erm_std integration)
gcta_add_regression_test(workflow.erm_center test_expression.py erm_center integration)
gcta_add_regression_test(workflow.erm_individual test_expression.py erm_individual integration)
gcta_add_regression_test(workflow.erm_gz test_expression.py erm_gz integration)
gcta_add_regression_test(error.expression_duplicate_probe test_expression.py
    duplicate_probe integration)
gcta_add_regression_test(workflow.ecojo_select test_expression.py ecojo_select integration)
gcta_add_regression_test(workflow.ecojo_blup test_expression.py ecojo_blup integration)
gcta_add_regression_test(workflow.ecojo_no_signal test_expression.py ecojo_no_signal integration)
gcta_add_regression_test(workflow.ecojo_collinear test_expression.py ecojo_collinear integration)
gcta_add_regression_test(workflow.erm_shared_missing test_expression.py
    erm_shared_missing integration)
gcta_add_regression_test(error.erm_invalid_algorithm test_expression.py
    erm_invalid_algorithm integration)
gcta_add_regression_test(error.erm_gz_io test_expression.py erm_gz_io_error integration PLATFORM linux)
set_tests_properties(error.erm_gz_io PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP:")
gcta_add_regression_test(error.expression_duplicate_sample test_expression.py
    duplicate_sample integration)
gcta_add_regression_test(workflow.ecojo_single_signal test_expression.py
    ecojo_single_signal integration)
gcta_add_regression_test(workflow.ecojo_backward test_expression.py ecojo_backward integration)
gcta_add_regression_test(workflow.ecojo_many_signals test_expression.py
    ecojo_many_signals integration)
gcta_add_regression_test(workflow.ecojo_collinear_skip test_expression.py
    ecojo_collinear_skip integration)
gcta_add_regression_test(workflow.ecojo_blup_zero test_expression.py ecojo_blup_zero integration)
gcta_add_regression_test(workflow.ecojo_blup_lu test_expression.py ecojo_blup_lu integration)
gcta_add_regression_test(error.ecojo_too_many test_expression.py ecojo_too_many integration)
gcta_add_regression_test(error.ecojo_output_errors test_expression.py
    ecojo_output_errors integration)
gcta_add_regression_test(format.raw_modern test_raw.py modern integration REFERENCE)
gcta_add_regression_test(format.raw_old test_raw.py old integration REFERENCE)
gcta_add_regression_test(error.raw_snp_mismatch test_raw.py mismatch integration)
gcta_add_regression_test(workflow.simu_qt test_simu.py qt integration)
gcta_add_regression_test(workflow.simu_cc test_simu.py cc integration)
gcta_add_regression_test(workflow.simu_emb test_simu.py emb integration)
set(GCTA_TEST_SIMU_EMB_PRELOAD "$<TARGET_FILE:gcta_test_random_device>")
if(DEFINED ENV{LD_PRELOAD} AND NOT "$ENV{LD_PRELOAD}" STREQUAL "")
    set(GCTA_TEST_SIMU_EMB_PRELOAD "$ENV{LD_PRELOAD}:$<TARGET_FILE:gcta_test_random_device>")
endif()
if(LINUX)
    set_tests_properties(workflow.simu_emb PROPERTIES

        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1;LD_PRELOAD=${GCTA_TEST_SIMU_EMB_PRELOAD}")
endif()
gcta_add_regression_test(error.simu_seed test_simu.py bad_seed integration)
gcta_add_regression_test(workflow.fst test_fst.py output integration)
gcta_add_regression_test(grm.subpopulation test_population.py subpop_grm integration REFERENCE)
gcta_add_regression_test(binary.fastgwa_lr test_binary.py fastgwa_lr_savebin integration BASELINE)
gcta_add_regression_test(binary.fastgwa_glmm test_binary.py fastgwa_glmm_savebin integration BASELINE)
gcta_add_regression_test(error.missing_input test_errors.py missing_input integration)
gcta_add_regression_test(error.truncated_bed test_errors.py truncated_bed integration)
gcta_add_regression_test(error.unwritable_output test_errors.py unwritable_output integration)
gcta_add_regression_test(error.grm_short_write test_errors.py grm_short_write integration PLATFORM linux)
set_tests_properties(error.grm_short_write PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP:")
gcta_add_regression_test(cli.typed_entry.contract test_main.py contract integration REFERENCE)
gcta_add_regression_test(cli.legacy_compat test_legacy_compat.py compat integration)
gcta_add_regression_test(error.ld_invalid_window test_errors.py ld_invalid_window integration)
gcta_add_regression_test(error.ld_file_sparse test_errors.py ld_file_sparse integration)
gcta_add_regression_test(analysis.ld test_ld.py matrix integration REFERENCE)
gcta_add_regression_test(analysis.acat test_acat.py output integration)
# The v2 module behaviors without a focused typed suite keep independent
# numerical oracles here; their invocations drive the typed command tree.
gcta_add_regression_test(cli.v2_flags.components test_v2_flags.py components integration)
gcta_add_regression_test(cli.v2_flags.partitions test_v2_flags.py partitions integration)
gcta_add_regression_test(cli.v2_flags.acat_wind test_v2_flags.py acat_wind integration)
gcta_add_regression_test(cli.v2_flags.allowlisted_noops test_v2_flags.py allowlisted_noops integration)
gcta_add_regression_test(error.acat_missing_input test_acat.py missing_input integration)
gcta_add_regression_test(model.lr_roundtrip test_model.py model_lr integration BASELINE)
gcta_add_regression_test(model.lr_reordered_roundtrip test_model.py model_lr_reordered integration BASELINE)
gcta_add_regression_test(model.mlm_roundtrip test_model.py model_mlm integration BASELINE)
gcta_add_regression_test(model.exact_roundtrip test_model.py model_exact integration BASELINE)
gcta_add_regression_test(model.glmm_roundtrip test_model.py model_glmm integration BASELINE)
gcta_add_regression_test(format.bgen_subset test_formats.py bgen_subset integration BASELINE)
gcta_add_regression_test(format.bgen_make_bed_dosage test_bgen_coverage.py p2_make_bed integration)
gcta_add_regression_test(grm.bgen_dominance test_bgen_coverage.py p3_dominance integration)
gcta_add_regression_test(format.bgen_update_freq test_bgen_coverage.py p4_update_freq integration)
gcta_add_regression_test(format.bgen_compression test_bgen_coverage.py p5_compression integration)
gcta_add_regression_test(format.bgen_recodet test_bgen_coverage.py p6_recodet integration)
gcta_add_regression_test(grm.bgen_xchr test_bgen_coverage.py p13_chrx integration)
gcta_add_regression_test(analysis.marker_gene_sets test_marker.py gene_sets integration)
gcta_add_regression_test(format.pvar_layouts test_marker.py pvar_layouts integration)
gcta_add_regression_test(error.pvar_layouts test_marker.py pvar_errors integration)
gcta_add_regression_test(format.bgen_filters test_marker.py bgen_filters integration)
gcta_add_regression_test(error.bgen_indexes test_marker.py bgen_index_errors integration)
gcta_add_regression_test(format.make_bed test_make_bed.py plink integration)
gcta_add_regression_test(format.make_bed_dense test_make_bed.py dense integration)
gcta_add_regression_test(format.make_bed_bgen test_make_bed.py bgen integration)
gcta_add_regression_test(format.pgen_hardcall test_pgen.py hardcall integration)
gcta_add_regression_test(format.pgen_dosage test_pgen.py dosage integration)
gcta_add_regression_test(format.pgen_xchr test_pgen.py xchr integration)
gcta_add_regression_test(format.mach_dosage test_dosage.py mach integration)
gcta_add_regression_test(format.beagle_dosage test_dosage.py beagle integration)
gcta_add_regression_test(error.dosage_cojo_sblup test_dosage_cojo.py conflict integration)
gcta_add_regression_test(format.mach_make_bed test_dosage_extra.py make_bed integration)
gcta_add_regression_test(format.mach_gz_make_bed test_dosage_extra.py make_bed_gz integration)
gcta_add_regression_test(format.mach_recode test_dosage_extra.py recode integration)
gcta_add_regression_test(format.mbfile test_multifile.py mbfile integration)
gcta_add_regression_test(format.mbgen test_multifile.py mbgen integration)
gcta_add_regression_test(format.mpfile test_multifile.py mpfile integration)
gcta_add_regression_test(geno.freqx test_freqx.py output integration)
gcta_add_regression_test(geno.freqx_maf test_freqx.py maf integration)
gcta_add_regression_test(geno.freqx_max_maf test_freqx.py max_maf integration)
gcta_add_regression_test(geno.freq_x_filtered test_freqx.py frequency_max_maf integration)
gcta_add_regression_test(geno.sum_x test_freqx.py sum_geno integration)
gcta_add_regression_test(geno.sum_x_maf test_freqx.py sum_geno_x_maf integration)
gcta_add_regression_test(error.freqx_no_x test_freqx.py no_x integration)

gcta_add_regression_test(linkage.numeric_symbols ${CMAKE_CURRENT_SOURCE_DIR}/platform/linux/test_linkage.py numeric_symbols integration PLATFORM linux LABELS backend backend-mkl)
set_tests_properties(linkage.numeric_symbols PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP:")
gcta_add_regression_test(backend.grm ${CMAKE_CURRENT_SOURCE_DIR}/platform/linux/test_backends.py grm integration PLATFORM linux LABELS backend backend-openblas backend-mkl)
set_tests_properties(backend.grm PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP:")
if(LINUX AND GCTA_TARGET_IS_X86)
    # The OpenBLAS runtime override exists on x86 targets only, and its
    # "OpenBLAS unavailable" branch cannot run on a host that has libopenblaso,
    # so the shim hides the library from dlopen. Pass the library path instead
    # of overwriting LD_PRELOAD, which would remove the ASan runtime under the
    # sanitizer gate.
    set_tests_properties(backend.grm PROPERTIES
        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1;GCTA_TEST_DLOPEN_OPENBLAS_UNAVAILABLE_LIBRARY=$<TARGET_FILE:gcta_test_dlopen_openblas_unavailable>")
endif()

if(LINUX)
    add_test(
        NAME package.linux_dependencies
        COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/platform/linux/package_dependencies_test.sh"
            "${CMAKE_SOURCE_DIR}/scripts/linux/package.sh"
    )
    set_tests_properties(package.linux_dependencies PROPERTIES LABELS "unit;platform-linux" TIMEOUT 30)
endif()

# Linux and macOS share the runtime-only install contract; the smoke test
# runs wherever it is registered and says on macOS what it cannot prove.
if(UNIX)
    add_test(
        NAME install.runtime
        COMMAND ${CMAKE_COMMAND}
            -DGCTA_INSTALL_TEST_BINARY_DIR=${CMAKE_BINARY_DIR}
            -DGCTA_INSTALL_TEST_PREFIX=${CMAKE_INSTALL_PREFIX}
            -DGCTA_INSTALL_TEST_WORK=${CMAKE_CURRENT_BINARY_DIR}/output/install.runtime
            -DGCTA_INSTALL_TEST_DATA=${GCTA_TEST_DATA}
            -P ${CMAKE_CURRENT_SOURCE_DIR}/install_smoke.cmake
    )
    set_tests_properties(install.runtime PROPERTIES LABELS "integration;platform-unix" TIMEOUT 120)
endif()

# The installable gcta::linalg package comes from the standalone linalg/
# project, so its smoke test configures that project on its own, installs the
# variants of the platform (mkl and eigen on Linux, eigen on macOS) and
# consumes every installed package. Eigen is this build's CPM tree, so the
# test needs no network.
if(LINUX OR APPLE)
    set(gcta_linalg_smoke_arguments
        -DGCTA_LINALG_SOURCE_DIR=${CMAKE_SOURCE_DIR}/linalg
        -DGCTA_LINALG_WORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/output/install.linalg_package
        -DEigen3_DIR=${eigen_BINARY_DIR}
        -DCMAKE_GENERATOR=${CMAKE_GENERATOR})
    if(MKL_DIR)
        list(APPEND gcta_linalg_smoke_arguments -DMKL_DIR=${MKL_DIR})
    endif()
    if(GCTA_LIBOMP_ROOT)
        list(APPEND gcta_linalg_smoke_arguments -DGCTA_LIBOMP_ROOT=${GCTA_LIBOMP_ROOT})
    endif()
    add_test(
        NAME install.linalg_package
        COMMAND ${CMAKE_COMMAND} ${gcta_linalg_smoke_arguments}
            -P ${CMAKE_CURRENT_SOURCE_DIR}/linalg_package_smoke.cmake
    )
    if(APPLE)
        set(gcta_linalg_smoke_labels "platform-unix")
    else()
        set(gcta_linalg_smoke_labels "platform-linux")
    endif()
    set_tests_properties(install.linalg_package PROPERTIES LABELS "integration;${gcta_linalg_smoke_labels}" TIMEOUT 600)
    unset(gcta_linalg_smoke_arguments)
    unset(gcta_linalg_smoke_labels)
endif()

get_property(GCTA_LEDGER_DEPENDENCIES GLOBAL PROPERTY GCTA_LEDGER_TESTS)
add_test(
    NAME cli.ledger.coverage
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/audit_cli_ledger.py"
        --source "${CMAKE_SOURCE_DIR}"
        --build "${CMAKE_BINARY_DIR}"
        --run
)
# The ledger reruns its mapped tests in the same work directories, so the
# nested run must not overlap any outer test.
set_tests_properties(cli.ledger.coverage PROPERTIES
    LABELS "audit;platform-shared"
    TIMEOUT 600
    DEPENDS "${GCTA_LEDGER_DEPENDENCIES}"
    RUN_SERIAL TRUE
    ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
)

gcta_add_regression_test(analysis.fastgwa_variant_errors test_fastgwa_variants.py option_errors integration)
gcta_add_regression_test(analysis.fastgwa_inverse_errors test_fastgwa_variants.py inverse_errors integration)
gcta_add_regression_test(model.linear_model_errors test_fastgwa_variants.py model_linear_errors integration)
gcta_add_regression_test(model.binary_model_errors test_fastgwa_variants.py model_binary_errors integration)
gcta_add_regression_test(grm.keep_remove test_grm_variants.py keep_remove unit REFERENCE)
gcta_add_regression_test(error.grm_partitions test_grm_variants.py partition_errors integration)
gcta_add_regression_test(grm.cutoff_without_counts test_grm_variants.py cutoff_without_counts unit REFERENCE)
gcta_add_regression_test(grm.prune_value test_grm_variants.py prune_value unit REFERENCE)
gcta_add_regression_test(error.bim_format test_marker_edges.py bim_errors integration)
gcta_add_regression_test(error.chr_filter test_marker_edges.py chromosome_errors integration)
gcta_add_regression_test(format.ref_allele_ld test_marker_edges.py ref_allele_ld integration)
gcta_add_regression_test(error.bgen_zstd test_marker_edges.py bgen_zstd_errors integration)
gcta_add_regression_test(analysis.he_empty_grm test_he_edges.py empty_grm integration)

gcta_add_regression_test(analysis.he_matrix.bivar_missing test_he_matrix.py bivar_missing integration)
gcta_add_regression_test(analysis.he_matrix.bivar_multigrm test_he_matrix.py bivar_multigrm integration)
gcta_add_regression_test(analysis.he_matrix.regression_multigrm test_he_matrix.py regression_multigrm integration)
gcta_add_regression_test(analysis.he_matrix.grm_errors test_he_matrix.py grm_errors integration)
gcta_add_regression_test(analysis.he_matrix.bivar_errors test_he_matrix.py bivar_errors integration)

gcta_add_regression_test(analysis.cojo_matrix.select test_cojo_matrix.py select integration REFERENCE)
gcta_add_regression_test(analysis.cojo_matrix.backward test_cojo_matrix.py backward integration REFERENCE)
gcta_add_regression_test(analysis.cojo_matrix.forward test_cojo_matrix.py forward integration REFERENCE)
gcta_add_regression_test(analysis.cojo_matrix.joint_only test_cojo_matrix.py joint_only integration REFERENCE)
gcta_add_regression_test(analysis.cojo_matrix.top_snps test_cojo_matrix.py top_snps integration REFERENCE)
gcta_add_regression_test(analysis.cojo_matrix.no_signal test_cojo_matrix.py no_signal integration REFERENCE)
gcta_add_regression_test(analysis.cojo_matrix.conditional test_cojo_matrix.py conditional integration REFERENCE)
gcta_add_regression_test(analysis.cojo_matrix.genomic_control test_cojo_matrix.py genomic_control integration REFERENCE)
gcta_add_regression_test(analysis.cojo_matrix.sblup test_cojo_matrix.py sblup integration REFERENCE)
gcta_add_regression_test(analysis.cojo_matrix.errors test_cojo_matrix.py errors integration)
gcta_add_regression_test(analysis.cojo_matrix.output_errors test_cojo_matrix.py output_errors integration)

gcta_add_regression_test(cli.typed_cojo.artifacts test_new_cojo_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_cojo.errors test_new_cojo_cli.py errors integration)

gcta_add_regression_test(cli.typed_data.artifacts test_new_data_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_data.errors test_new_data_cli.py errors integration)
set_tests_properties(cli.typed_data.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.typed_data.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.typed_grm.artifacts test_new_grm_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_grm.errors test_new_grm_cli.py errors integration)
gcta_add_regression_test(cli.typed_grm.operations test_new_grm_cli.py operations integration REFERENCE)
gcta_add_regression_test(cli.typed_grm.operation_errors test_new_grm_cli.py operation_errors integration)
set_tests_properties(cli.typed_grm.operations PROPERTIES TIMEOUT 600)
set_tests_properties(cli.typed_grm.operation_errors PROPERTIES TIMEOUT 300)
gcta_add_regression_test(cli.typed_grm.v2_artifacts test_new_grm_cli.py v2_artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_grm.v2_errors test_new_grm_cli.py v2_errors integration)
set_tests_properties(cli.typed_grm.v2_artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.typed_grm.v2_errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.typed_population_pc.artifacts test_new_population_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_population_pc.errors test_new_population_cli.py errors integration)
set_tests_properties(cli.typed_population_pc.artifacts PROPERTIES TIMEOUT 300)
set_tests_properties(cli.typed_population_pc.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.typed_bat.artifacts test_new_bat_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_bat.errors test_new_bat_cli.py errors integration)
set_tests_properties(cli.typed_bat.artifacts PROPERTIES TIMEOUT 300)
set_tests_properties(cli.typed_bat.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.typed_reml.univariate test_new_reml_cli.py univariate integration REFERENCE)
gcta_add_regression_test(cli.typed_reml.bivariate test_new_reml_cli.py bivariate integration REFERENCE)
gcta_add_regression_test(cli.typed_reml.errors test_new_reml_cli.py errors integration)
set_tests_properties(cli.typed_reml.univariate PROPERTIES TIMEOUT 600)
set_tests_properties(cli.typed_reml.bivariate PROPERTIES TIMEOUT 600)
set_tests_properties(cli.typed_reml.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.typed_he.artifacts test_new_he_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_he.errors test_new_he_cli.py errors integration)
set_tests_properties(cli.typed_he.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.typed_he.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.typed_mlma.artifacts test_new_mlma_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_mlma.errors test_new_mlma_cli.py errors integration)
set_tests_properties(cli.typed_mlma.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.typed_mlma.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.typed_fastgwa.artifacts test_new_fastgwa_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_fastgwa.errors test_new_fastgwa_cli.py errors integration)
set_tests_properties(cli.typed_fastgwa.artifacts PROPERTIES TIMEOUT 1800)
set_tests_properties(cli.typed_fastgwa.errors PROPERTIES TIMEOUT 600)
if(LINUX OR APPLE)
    # MCREML seeds its Monte Carlo vectors from system_clock::now(). Pin that
    # external seed for genuine old/new byte differentials without changing it.
    # The drivers preload the library through LD_PRELOAD, or through
    # DYLD_INSERT_LIBRARIES on macOS. The library path is passed instead of
    # overwriting the preload variable, which would remove the ASan runtime
    # under the sanitizer gate.
    set_tests_properties(cli.typed_fastgwa.artifacts PROPERTIES
        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1;GCTA_TEST_SYSTEM_CLOCK_LIBRARY=$<TARGET_FILE:gcta_test_system_clock>")
endif()

gcta_add_regression_test(cli.typed_ld.artifacts test_new_ld_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_ld.errors test_new_ld_cli.py errors integration)
set_tests_properties(cli.typed_ld.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.typed_ld.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.typed_blup_snp.artifacts test_new_blup_snp_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_blup_snp.errors test_new_blup_snp_cli.py errors integration)
set_tests_properties(cli.typed_blup_snp.artifacts PROPERTIES TIMEOUT 300)
set_tests_properties(cli.typed_blup_snp.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.typed_simu.artifacts test_new_simulation_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_simu.errors test_new_simulation_cli.py errors integration)
set_tests_properties(cli.typed_simu.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.typed_simu.errors PROPERTIES TIMEOUT 300)
# The simulator draws its environmental noise from std::random_device, so the
# reference-vs-typed differential needs the same pinned device on both sides
# (the effects .par is seed-deterministic either way).
set(GCTA_TEST_SIMU_PRELOAD "$<TARGET_FILE:gcta_test_random_device>")
if(DEFINED ENV{LD_PRELOAD} AND NOT "$ENV{LD_PRELOAD}" STREQUAL "")
    set(GCTA_TEST_SIMU_PRELOAD "$ENV{LD_PRELOAD}:$<TARGET_FILE:gcta_test_random_device>")
endif()
if(LINUX)
    set_tests_properties(cli.typed_simu.artifacts PROPERTIES
        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1;LD_PRELOAD=${GCTA_TEST_SIMU_PRELOAD}")
endif()

gcta_add_regression_test(cli.typed_hapmap_distance.artifacts test_new_hapmap_distance_cli.py artifacts integration REFERENCE)
gcta_add_regression_test(cli.typed_hapmap_distance.errors test_new_hapmap_distance_cli.py errors integration)
set_tests_properties(cli.typed_hapmap_distance.artifacts PROPERTIES TIMEOUT 300)
set_tests_properties(cli.typed_hapmap_distance.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.typed_mr.artifacts test_new_mr_cli.py artifacts integration)
gcta_add_regression_test(cli.typed_mr.errors test_new_mr_cli.py errors integration)
set_tests_properties(cli.typed_mr.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.typed_mr.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.typed_eqtl.artifacts test_new_eqtl_cli.py artifacts integration)
gcta_add_regression_test(cli.typed_eqtl.errors test_new_eqtl_cli.py errors integration)
set_tests_properties(cli.typed_eqtl.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.typed_eqtl.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(analysis.mlma_matrix.mgrm_covariates test_mlma_matrix.py mgrm_covariates integration)
gcta_add_regression_test(analysis.mlma_matrix.subtract test_mlma_matrix.py subtract integration)
gcta_add_regression_test(analysis.mlma_matrix.no_adjust test_mlma_matrix.py no_adjust integration)
gcta_add_regression_test(analysis.mlma_matrix.loco_covariates test_mlma_matrix.py loco_covariates integration)
gcta_add_regression_test(analysis.mlma_matrix.errors test_mlma_matrix.py errors integration)

gcta_add_regression_test(analysis.reml_matrix.univariate_filters test_reml_matrix.py univariate_filters integration)
gcta_add_regression_test(analysis.reml_matrix.univariate_mgrm test_reml_matrix.py univariate_mgrm integration)
gcta_add_regression_test(analysis.reml_matrix.bivariate_filters test_reml_matrix.py bivariate_filters integration)
gcta_add_regression_test(analysis.reml_matrix.bivariate_mgrm test_reml_matrix.py bivariate_mgrm integration)
gcta_add_regression_test(analysis.reml_matrix.bivariate_fixed_rg test_reml_matrix.py bivariate_fixed_rg integration)
gcta_add_regression_test(analysis.reml_matrix.errors test_reml_matrix.py errors integration)

foreach(scenario IN ITEMS
    psam_layouts pheno_errors sex_filter covar_errors covar_headers test_covar_without_data)
    gcta_add_regression_test(pheno.matrix.${scenario} test_pheno_covar_matrix.py ${scenario} integration)
endforeach()

gcta_add_regression_test(workflow.pcadjust_qc test_pcadjust_matrix.py nonfatal_qc integration REFERENCE)
gcta_add_regression_test(workflow.pcadjust_reference_index_zero test_pcadjust_matrix.py reference_index_zero integration)
gcta_add_regression_test(workflow.pcadjust_negative_variance test_pcadjust_matrix.py negative_variance integration)
gcta_add_regression_test(error.pcadjust_missing_metafile test_pcadjust_matrix.py missing_metafile integration)
gcta_add_regression_test(workflow.pcadjust.gz_inputs test_pcadjust_matrix.py gz_inputs integration)
gcta_add_regression_test(workflow.pcadjust_repeatability test_pcadjust_matrix.py repeatability integration REFERENCE)

gcta_add_regression_test(workflow.pca_loading_ref_allele test_pca_matrix.py pc_loading_ref_allele integration REFERENCE)
gcta_add_regression_test(workflow.project_loading_allele_swap test_pca_matrix.py project_allele_swap integration REFERENCE)
gcta_add_regression_test(error.project_loading_too_many test_pca_matrix.py project_too_many integration)

gcta_add_regression_test(analysis.fst_three_populations test_population_matrix.py fst_three_populations integration)
gcta_add_regression_test(workflow.paa_allele_table test_population_matrix.py paa_allele_table integration)
gcta_add_regression_test(workflow.hapmap_distance_edges test_population_matrix.py distance_edges integration)

gcta_add_regression_test(analysis.ld_secondary_blocks test_ld_matrix.py spread_secondary integration REFERENCE)
gcta_add_regression_test(error.ld_matrix_errors test_ld_matrix.py ld_errors integration)

gcta_add_regression_test(workflow.mbat_gene_snpset test_fastbat_matrix.py mbat_gene_snpset integration)
gcta_add_regression_test(workflow.fastbat_large_skips test_fastbat_matrix.py fastbat_large_skips integration)

gcta_add_regression_test(error.gsmr_option_matrix test_mr_matrix.py gsmr_options_errors integration)
gcta_add_regression_test(workflow.gsmr_reverse test_mr_matrix.py gsmr_reverse integration)
gcta_add_regression_test(workflow.gsmr_qc test_mr_matrix.py gsmr_qc integration)
gcta_add_regression_test(workflow.gsmr_effect_multi test_mr_matrix.py gsmr_effect_multi integration)
gcta_add_regression_test(workflow.gsmr_short_instruments test_mr_matrix.py gsmr_short_instruments integration)
gcta_add_regression_test(workflow.gsmr_reverse_heidi test_mr_matrix.py gsmr_reverse_heidi integration)
gcta_add_regression_test(workflow.mtcojo_qc test_mr_matrix.py mtcojo_qc integration)
gcta_add_regression_test(error.mtcojo_ld_errors test_mr_matrix.py mtcojo_ld_errors integration)
gcta_add_regression_test(error.mtcojo_short_ldsc test_mr_matrix.py mtcojo_short_ldsc integration)
gcta_add_regression_test(error.mtcojo_gsmr_short test_mr_matrix.py mtcojo_gsmr_short integration)
gcta_add_regression_test(workflow.mtcojo_freq_qc test_mr_matrix.py mtcojo_freq_qc integration)

foreach(scenario IN ITEMS
    bgen_index_corrupt bgen_header_variants format_edges ref_allele_edges chromosome_filters pvar_edges)
    gcta_add_regression_test(analysis.marker_matrix.${scenario} test_marker_matrix.py ${scenario} integration)
endforeach()

gcta_add_regression_test(analysis.grm_matrix.operations test_grm_matrix.py grm_operations integration REFERENCE)
gcta_add_regression_test(analysis.grm_matrix.errors test_grm_matrix.py grm_errors integration)
gcta_add_regression_test(analysis.grm_matrix.manipulation_errors test_grm_matrix.py grm_manipulation_errors integration)

foreach(scenario IN ITEMS
    legacy_updates legacy_filters legacy_dosage_edges legacy_multifile_edges subpopulation_edges)
    gcta_add_regression_test(analysis.genotype_matrix.${scenario} test_genotype_matrix.py ${scenario} integration REFERENCE)
endforeach()

gcta_add_regression_test(analysis.geno_matrix.option_errors test_geno_matrix.py option_errors integration)

foreach(scenario IN ITEMS
    vg_estimators grammar_features error_paths binary_features burden_features)
    set(scenario_flags)
    if(scenario STREQUAL "burden_features")
        set(scenario_flags REFERENCE)
    endif()
    gcta_add_regression_test(analysis.fastgwa_matrix.${scenario} test_fastgwa_matrix.py ${scenario} integration ${scenario_flags})
endforeach()
# The only scenario of the matrix that runs MCREML: without the pinned clock
# its Monte Carlo seed follows the wall clock and the oracle becomes flaky.
if(LINUX OR APPLE)
    set_tests_properties(analysis.fastgwa_matrix.vg_estimators PROPERTIES
        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1;GCTA_TEST_SYSTEM_CLOCK_LIBRARY=$<TARGET_FILE:gcta_test_system_clock>")
endif()

# Independent numerical oracles for flags that previously had only a baseline comparison.
gcta_add_regression_test(analysis.pca_oracle test_pca_oracle.py pca unit REFERENCE)
gcta_add_regression_test(analysis.pca_mgrm_oracle test_pca_oracle.py mgrm_pca unit)
gcta_add_regression_test(analysis.prevalence_oracle.univariate test_prevalence_oracle.py univariate unit)
gcta_add_regression_test(analysis.prevalence_oracle.bivariate test_prevalence_oracle.py bivariate unit)
gcta_add_regression_test(analysis.mlma_oracle.mlma test_mlma_oracle.py mlma unit)
gcta_add_regression_test(analysis.mlma_oracle.subtract test_mlma_oracle.py subtract unit)
gcta_add_regression_test(analysis.mlma_oracle.no_adjust test_mlma_oracle.py no_adjust unit)
gcta_add_regression_test(analysis.mlma_oracle.no_preadj test_mlma_oracle.py no_preadj unit)
gcta_add_regression_test(analysis.mlma_oracle.mlma_batch test_mlma_oracle.py mlma_batch unit)
gcta_add_regression_test(analysis.mlma_oracle.no_adjust_batch test_mlma_oracle.py no_adjust_batch unit)
gcta_add_regression_test(analysis.reml_grid.univariate test_reml_grid_oracle.py univariate unit)
gcta_add_regression_test(analysis.reml_grid.no_constrain test_reml_grid_oracle.py no_constrain unit)
gcta_add_regression_test(analysis.reml_grid.bivariate test_reml_grid_oracle.py bivariate unit)
gcta_add_regression_test(analysis.reml_grid.allow_no_converge test_reml_grid_oracle.py allow_no_converge unit)
gcta_add_regression_test(analysis.fastgwa_oracle.lr test_fastgwa_oracle.py lr unit)
gcta_add_regression_test(analysis.fastgwa_oracle.mlm test_fastgwa_oracle.py mlm unit)
gcta_add_regression_test(analysis.fastgwa_oracle.exact test_fastgwa_oracle.py exact unit)
gcta_add_regression_test(analysis.ld_oracle.score test_ld_oracle.py score unit REFERENCE)
gcta_add_regression_test(analysis.ld_oracle.score_cutoff test_ld_oracle.py score_cutoff unit REFERENCE)
gcta_add_regression_test(analysis.ld_oracle.score_adjusted test_ld_oracle.py score_adjusted unit REFERENCE)
gcta_add_regression_test(analysis.ld_oracle.pruning test_ld_oracle.py pruning unit REFERENCE)
gcta_add_regression_test(analysis.ld_oracle.ld_i test_ld_oracle.py ld_i unit REFERENCE)
gcta_add_regression_test(analysis.grm_cutoff_oracle test_grm_cutoff_oracle.py cutoff unit REFERENCE)

# The MCP server translates every tool into the typed CLI; the smoke test
# captures each tool's argv and runs representative families end to end.
gcta_add_regression_test(mcp.server test_mcp_server.py smoke integration)
set_tests_properties(mcp.server PROPERTIES TIMEOUT 300)
