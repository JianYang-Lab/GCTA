set(GCTA_TEST_DATA "${CMAKE_CURRENT_SOURCE_DIR}/data")
set(GCTA_TEST_REGRESSION "${CMAKE_CURRENT_SOURCE_DIR}/regression")
set(GCTA_LEGACY_REFERENCE "" CACHE FILEPATH "Reference gcta64 for differential tests")
if(LINUX)
    add_library(gcta_test_random_device SHARED random_device_determinism.cpp)
    gcta_enable_project_warnings(gcta_test_random_device)
    add_library(gcta_test_system_clock SHARED system_clock_determinism.cpp)
    gcta_enable_project_warnings(gcta_test_system_clock)
endif()

add_test(
    NAME cli.legacy.differential.manifest
    COMMAND ${Python3_EXECUTABLE} "${GCTA_TEST_REGRESSION}/test_legacy_differential.py" --list
)
set_tests_properties(cli.legacy.differential.manifest PROPERTIES
    LABELS "audit" TIMEOUT 30 ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
)
if(GCTA_LEGACY_REFERENCE)
    if(NOT EXISTS "${GCTA_LEGACY_REFERENCE}")
        message(FATAL_ERROR "GCTA_LEGACY_REFERENCE does not exist: ${GCTA_LEGACY_REFERENCE}")
    endif()
    add_test(
        NAME cli.legacy.differential.clean
        COMMAND ${CMAKE_COMMAND} -E remove_directory
            "${CMAKE_CURRENT_BINARY_DIR}/output/cli.legacy.differential"
    )
    set_tests_properties(cli.legacy.differential.clean PROPERTIES
        LABELS "differential" FIXTURES_SETUP "legacy_differential_work"
    )
    add_test(
        NAME cli.legacy.differential
        COMMAND ${Python3_EXECUTABLE} "${GCTA_TEST_REGRESSION}/test_legacy_differential.py"
            --old-gcta "${GCTA_LEGACY_REFERENCE}"
            --new-gcta $<TARGET_FILE:gcta64>
            --data "${GCTA_TEST_DATA}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/output/cli.legacy.differential"
            $<$<BOOL:${LINUX}>:--preload>
            $<$<BOOL:${LINUX}>:$<TARGET_FILE:gcta_test_random_device>>
    )
    set_tests_properties(cli.legacy.differential PROPERTIES
        LABELS "differential" TIMEOUT 3700 ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
        FIXTURES_REQUIRED "legacy_differential_work"
    )
endif()

add_test(
    NAME data.integrity
    COMMAND ${Python3_EXECUTABLE} "${GCTA_TEST_DATA}/download.py" --check
)
set_tests_properties(data.integrity PROPERTIES LABELS "data" TIMEOUT 30)

function(gcta_add_regression_test test_name script scenario label)
    add_test(
        NAME ${test_name}
        COMMAND ${Python3_EXECUTABLE} "${GCTA_TEST_REGRESSION}/${script}"
            --gcta $<TARGET_FILE:gcta64>
            --data "${GCTA_TEST_DATA}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/output/${test_name}"
            --scenario ${scenario}
    )
    set_tests_properties(${test_name} PROPERTIES
        LABELS "${label}"
        TIMEOUT 120
        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
    )
    set_property(GLOBAL APPEND PROPERTY GCTA_LEDGER_TESTS ${test_name})
endfunction()

function(gcta_link_math target)
    if(APPLE)
        target_include_directories(${target} PRIVATE ${VECLIB_INCLUDE_DIR} ${OPENBLAS_INCLUDE_DIR})
        target_link_libraries(${target} ${ACCELERATE_LIBRARY})
    else()
        target_link_libraries(${target} MKL::MKL)
    endif()
endfunction()

# Every unit test target is a single .cpp of the same name. The helper keeps
# the executable, include directory and test registration in one place; the
# keywords carry the per-test deviations.
function(gcta_add_unit_test test_name target)
    cmake_parse_arguments(PARSE_ARGV 2 arg "MATH" "" "LIBRARIES;ARGS;ENVIRONMENT")
    add_executable(${target} ${target}.cpp)
    gcta_enable_project_warnings(${target})
    target_include_directories(${target} PRIVATE "${CMAKE_SOURCE_DIR}/include")
    if(arg_LIBRARIES)
        target_link_libraries(${target} ${arg_LIBRARIES})
    endif()
    if(arg_MATH)
        gcta_link_math(${target})
    endif()
    add_test(NAME ${test_name} COMMAND ${target} ${arg_ARGS})
    set_tests_properties(${test_name} PROPERTIES LABELS "unit" TIMEOUT 120)
    if(arg_ENVIRONMENT)
        set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "${arg_ENVIRONMENT}")
    endif()
endfunction()

add_test(
    NAME cli.ledger.audit
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/audit_cli_ledger.py"
        --source "${CMAKE_SOURCE_DIR}"
        --build "${CMAKE_BINARY_DIR}"
)
set_tests_properties(cli.ledger.audit PROPERTIES
    LABELS "audit"
    TIMEOUT 30
    ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
)

add_test(
    NAME cli.capability_ledger.audit
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/audit_cli_capability_ledger.py"
    --source "${CMAKE_SOURCE_DIR}"
    --build "${CMAKE_BINARY_DIR}"
)
set_tests_properties(cli.capability_ledger.audit PROPERTIES
    LABELS "audit"
    TIMEOUT 30
    ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
)

add_test(
    NAME build.include_dependencies.audit
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/audit_include_dependencies.py" --source "${CMAKE_SOURCE_DIR}"
)
set_tests_properties(build.include_dependencies.audit PROPERTIES
    LABELS "audit"
    TIMEOUT 30
    ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
)

find_program(CLANG_FORMAT_EXECUTABLE clang-format)
find_program(RUFF_EXECUTABLE ruff)
if(CLANG_FORMAT_EXECUTABLE AND RUFF_EXECUTABLE)
    add_test(
        NAME style.audit
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/audit_style.py"
            --source "${CMAKE_SOURCE_DIR}"
            --clang-format "${CLANG_FORMAT_EXECUTABLE}"
            --ruff "${RUFF_EXECUTABLE}"
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
    )
    set_tests_properties(style.audit PROPERTIES
        LABELS "audit"
        TIMEOUT 900
        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
    )
else()
    message(STATUS "style.audit skipped: clang-format/ruff not found")
endif()

# Remove the work directories of passed tests; failed tests keep theirs.
add_custom_target(test-output-clean
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/clean_test_output.py"
        --build "${CMAKE_BINARY_DIR}" --remove-unknown
    COMMENT "Removing the output directories of passed tests"
)

gcta_add_regression_test(grm.standard test_grm.py standard unit)
gcta_add_regression_test(grm.weighted test_grm.py weighted unit)
gcta_add_regression_test(grm.missing test_grm.py missing unit)
gcta_add_regression_test(grm.threads test_grm.py threads integration)
gcta_add_regression_test(grm.sparse test_grm.py sparse integration)
gcta_add_regression_test(grm.snp_merge test_grm.py snp_merge integration)
gcta_add_regression_test(grm.partitions test_grm.py partitions integration)
gcta_add_regression_test(grm.xchr test_grm_x.py x integration)
gcta_add_regression_test(grm.dominance test_grm_x.py dominance integration)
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
gcta_add_regression_test(workflow.greml test_workflows.py greml integration)
gcta_add_regression_test(workflow.pca test_workflows.py pca integration)
gcta_add_regression_test(workflow.fastgwa_lr test_workflows.py fastgwa_lr integration)
gcta_add_regression_test(workflow.fastgwa_lr_nofilter test_workflows.py
    fastgwa_lr_nofilter integration)
gcta_add_regression_test(workflow.fastgwa_save_pheno test_save_pheno.py save_pheno integration)
gcta_add_regression_test(workflow.mlma test_workflows.py mlma integration)
gcta_add_regression_test(workflow.fastgwa_exact test_workflows.py fastgwa_exact integration)
gcta_add_regression_test(workflow.fastgwa_mlm test_workflows.py fastgwa_mlm integration)
gcta_add_regression_test(workflow.fastgwa_glmm test_workflows.py fastgwa_glmm integration)
gcta_add_regression_test(analysis.burden test_burden.py binary integration)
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
gcta_add_regression_test(workflow.mlma_loco test_workflows.py mlma_loco integration)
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
gcta_add_regression_test(error.erm_gz_io test_expression.py erm_gz_io_error integration)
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
gcta_add_regression_test(format.raw_modern test_raw.py modern integration)
gcta_add_regression_test(format.raw_old test_raw.py old integration)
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
gcta_add_regression_test(grm.subpopulation test_population.py subpop_grm integration)
gcta_add_regression_test(binary.fastgwa_lr test_binary.py fastgwa_lr_savebin integration)
gcta_add_regression_test(binary.fastgwa_glmm test_binary.py fastgwa_glmm_savebin integration)
gcta_add_regression_test(error.missing_input test_errors.py missing_input integration)
gcta_add_regression_test(error.bad_magic test_errors.py bad_magic integration)
gcta_add_regression_test(error.truncated_bed test_errors.py truncated_bed integration)
gcta_add_regression_test(error.unwritable_output test_errors.py unwritable_output integration)
gcta_add_regression_test(error.grm_short_write test_errors.py grm_short_write integration)
set_tests_properties(error.grm_short_write PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP:")
gcta_add_regression_test(error.legacy_invalid_option test_errors.py
    legacy_invalid_option integration)
gcta_add_regression_test(error.main_options test_main.py errors integration)
gcta_add_regression_test(error.geno_options test_errors.py geno_options integration)
gcta_add_regression_test(legacy.grm_v1 test_legacy.py grm integration)
gcta_add_regression_test(legacy.freq_v1 test_legacy.py frequency integration)
gcta_add_regression_test(cli.threads_alias test_legacy.py threads_alias integration)
gcta_add_regression_test(cli.dispatch test_dispatch.py dual_paths integration)
gcta_add_regression_test(cli.subcommands.regression test_subcommands.py subcommands integration)
gcta_add_regression_test(cli.subcommands.families test_subcommand_families.py families integration)
set_tests_properties(cli.subcommands.families PROPERTIES TIMEOUT 300)
foreach(scenario IN ITEMS
    components filters pruning partitions multifile pgen_inputs bgen_dosage grm_merge ld
    fastgwa_lr fastgwa_exact fastgwa_grammar fastgwa_binary fastgwa_ge inversion_errors
    obsolete_errors gsmr gsmr_errors ecojo acat_wind allowlisted_noops)
    gcta_add_regression_test(cli.v2_flags.${scenario} test_v2_flags.py ${scenario} integration)
endforeach()
foreach(scenario IN ITEMS
    filters grm_controls ld_controls reml_controls reml_inputs bivar_controls mlma_controls
    simu_controls dosage_controls misc_controls)
    gcta_add_regression_test(cli.legacy_modifiers.${scenario} test_legacy_modifiers.py
        ${scenario} integration)
endforeach()
foreach(scenario IN ITEMS
    raw-files hapmap-genet-dst paa ibc make-grm-formats make-grm-d-formats make-grm-xchr-formats
    make-grm-inbred-formats recode ld ld-file ld-score-multi ld-score-region ld-max-rsq blup-snp
    cojo-select cojo-cond cojo-sblup fastbat-set fastbat-seg mbat-set gwas-adj-pc pc-loading
    project-loading hereg-bivar reml-variants grm-manipulate grm-merge grm-conversion grm-align
    make-bk grm-pca)
    gcta_add_regression_test(cli.legacy_commands.${scenario} test_legacy_commands.py
        ${scenario} integration)
endforeach()
gcta_add_regression_test(error.thread_conflict test_legacy.py thread_conflict integration)
gcta_add_regression_test(error.ld_invalid_window test_errors.py ld_invalid_window integration)
gcta_add_regression_test(error.ld_file_sparse test_errors.py ld_file_sparse integration)
gcta_add_regression_test(analysis.ld test_ld.py matrix integration)
gcta_add_regression_test(legacy.ld_score test_ld_legacy.py score integration)
gcta_add_regression_test(legacy.ld_pruning test_ld_legacy.py pruning integration)
gcta_add_regression_test(legacy.ld_large_split test_ld_blocks.py large_split integration)
gcta_add_regression_test(legacy.ld_dominance_split test_ld_blocks.py dominance_split integration)
gcta_add_regression_test(analysis.acat test_acat.py output integration)
gcta_add_regression_test(error.acat_missing_input test_acat.py missing_input integration)
gcta_add_regression_test(model.lr_roundtrip test_model.py model_lr integration)
gcta_add_regression_test(model.lr_reordered_roundtrip test_model.py model_lr_reordered integration)
gcta_add_regression_test(model.mlm_roundtrip test_model.py model_mlm integration)
gcta_add_regression_test(model.exact_roundtrip test_model.py model_exact integration)
gcta_add_regression_test(model.glmm_roundtrip test_model.py model_glmm integration)
gcta_add_regression_test(format.bgen_subset test_formats.py bgen_subset integration)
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
gcta_add_regression_test(error.freqx_no_x test_freqx.py no_x integration)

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

gcta_add_unit_test(cli.option_parser option_parser_test
    LIBRARIES optionparser legacyoptionspec optionspec)

gcta_add_unit_test(cli.option_spec_edges option_spec_edges_test LIBRARIES optionspec)

gcta_add_unit_test(cli.option_catalog option_catalog_test
    LIBRARIES legacyoptionspec optionparser optionspec)

gcta_add_unit_test(cli.subcommands subcommand_test LIBRARIES subcommand legacyoptionspec)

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

gcta_add_unit_test(cli.legacy_option_apply legacy_option_apply_test
    LIBRARIES legacygeneraloptions legacysimulationoptions legacycojooptions legacybatoptions
        legacyldoptions legacyremloptions legacydataoptions file_utils random_normal logger optionparser optionspec
        OpenMP::OpenMP_CXX)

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
gcta_add_regression_test(linkage.numeric_symbols test_linkage.py numeric_symbols integration)
set_tests_properties(linkage.numeric_symbols PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP:")
gcta_add_regression_test(backend.grm test_backends.py grm integration)
set_tests_properties(backend.grm PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP:")

if(LINUX)
    add_test(
        NAME install.runtime
        COMMAND ${CMAKE_COMMAND}
            -DGCTA_INSTALL_TEST_BINARY_DIR=${CMAKE_BINARY_DIR}
            -DGCTA_INSTALL_TEST_PREFIX=${CMAKE_INSTALL_PREFIX}
            -DGCTA_INSTALL_TEST_WORK=${CMAKE_CURRENT_BINARY_DIR}/output/install.runtime
            -DGCTA_INSTALL_TEST_DATA=${GCTA_TEST_DATA}
            -P ${CMAKE_CURRENT_SOURCE_DIR}/install_smoke.cmake
    )
    set_tests_properties(install.runtime PROPERTIES LABELS "integration" TIMEOUT 120)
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
    LABELS "audit"
    TIMEOUT 120
    DEPENDS "${GCTA_LEDGER_DEPENDENCIES}"
    RUN_SERIAL TRUE
    ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
)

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

gcta_add_regression_test(analysis.fastgwa_variant_errors test_fastgwa_variants.py option_errors integration)
gcta_add_regression_test(analysis.fastgwa_inverse_errors test_fastgwa_variants.py inverse_errors integration)
gcta_add_regression_test(model.linear_model_errors test_fastgwa_variants.py model_linear_errors integration)
gcta_add_regression_test(model.binary_model_errors test_fastgwa_variants.py model_binary_errors integration)
gcta_add_regression_test(grm.keep_remove test_grm_variants.py keep_remove unit)
gcta_add_regression_test(error.grm_partitions test_grm_variants.py partition_errors integration)
gcta_add_regression_test(grm.cutoff_without_counts test_grm_variants.py cutoff_without_counts unit)
gcta_add_regression_test(grm.prune_value test_grm_variants.py prune_value unit)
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

gcta_add_regression_test(analysis.cojo_matrix.select test_cojo_matrix.py select integration)
gcta_add_regression_test(analysis.cojo_matrix.backward test_cojo_matrix.py backward integration)
gcta_add_regression_test(analysis.cojo_matrix.forward test_cojo_matrix.py forward integration)
gcta_add_regression_test(analysis.cojo_matrix.joint_only test_cojo_matrix.py joint_only integration)
gcta_add_regression_test(analysis.cojo_matrix.top_snps test_cojo_matrix.py top_snps integration)
gcta_add_regression_test(analysis.cojo_matrix.no_signal test_cojo_matrix.py no_signal integration)
gcta_add_regression_test(analysis.cojo_matrix.conditional test_cojo_matrix.py conditional integration)
gcta_add_regression_test(analysis.cojo_matrix.genomic_control test_cojo_matrix.py genomic_control integration)
gcta_add_regression_test(analysis.cojo_matrix.sblup test_cojo_matrix.py sblup integration)
gcta_add_regression_test(analysis.cojo_matrix.errors test_cojo_matrix.py errors integration)
gcta_add_regression_test(analysis.cojo_matrix.output_errors test_cojo_matrix.py output_errors integration)

gcta_add_regression_test(cli.next_cojo.artifacts test_new_cojo_cli.py artifacts integration)
gcta_add_regression_test(cli.next_cojo.errors test_new_cojo_cli.py errors integration)

gcta_add_regression_test(cli.next_data.artifacts test_new_data_cli.py artifacts integration)
gcta_add_regression_test(cli.next_data.errors test_new_data_cli.py errors integration)
set_tests_properties(cli.next_data.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.next_data.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.next_grm.artifacts test_new_grm_cli.py artifacts integration)
gcta_add_regression_test(cli.next_grm.errors test_new_grm_cli.py errors integration)
gcta_add_regression_test(cli.next_grm.operations test_new_grm_cli.py operations integration)
gcta_add_regression_test(cli.next_grm.operation_errors test_new_grm_cli.py operation_errors integration)
set_tests_properties(cli.next_grm.operations PROPERTIES TIMEOUT 600)
set_tests_properties(cli.next_grm.operation_errors PROPERTIES TIMEOUT 300)
gcta_add_regression_test(cli.next_grm.v2_artifacts test_new_grm_cli.py v2_artifacts integration)
gcta_add_regression_test(cli.next_grm.v2_errors test_new_grm_cli.py v2_errors integration)
set_tests_properties(cli.next_grm.v2_artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.next_grm.v2_errors PROPERTIES TIMEOUT 300)
# The v2 rows add the pinned legacy reference to the byte differential: the
# raw v2 trigger spellings run on the reference and must reproduce the typed
# command's artifacts exactly.
if(GCTA_LEGACY_REFERENCE)
    set_property(TEST cli.next_grm.v2_artifacts APPEND PROPERTY ENVIRONMENT
        "GCTA_LEGACY_REFERENCE=${GCTA_LEGACY_REFERENCE}"
    )
endif()

gcta_add_regression_test(cli.next_population_pc.artifacts test_new_population_cli.py artifacts integration)
gcta_add_regression_test(cli.next_population_pc.errors test_new_population_cli.py errors integration)
set_tests_properties(cli.next_population_pc.artifacts PROPERTIES TIMEOUT 300)
set_tests_properties(cli.next_population_pc.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.next_bat.artifacts test_new_bat_cli.py artifacts integration)
gcta_add_regression_test(cli.next_bat.errors test_new_bat_cli.py errors integration)
set_tests_properties(cli.next_bat.artifacts PROPERTIES TIMEOUT 300)
set_tests_properties(cli.next_bat.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.next_reml.univariate test_new_reml_cli.py univariate integration)
gcta_add_regression_test(cli.next_reml.bivariate test_new_reml_cli.py bivariate integration)
gcta_add_regression_test(cli.next_reml.errors test_new_reml_cli.py errors integration)
set_tests_properties(cli.next_reml.univariate PROPERTIES TIMEOUT 600)
set_tests_properties(cli.next_reml.bivariate PROPERTIES TIMEOUT 600)
set_tests_properties(cli.next_reml.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.next_he.artifacts test_new_he_cli.py artifacts integration)
gcta_add_regression_test(cli.next_he.errors test_new_he_cli.py errors integration)
set_tests_properties(cli.next_he.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.next_he.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.next_mlma.artifacts test_new_mlma_cli.py artifacts integration)
gcta_add_regression_test(cli.next_mlma.errors test_new_mlma_cli.py errors integration)
set_tests_properties(cli.next_mlma.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.next_mlma.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.next_fastgwa.artifacts test_new_fastgwa_cli.py artifacts integration)
gcta_add_regression_test(cli.next_fastgwa.errors test_new_fastgwa_cli.py errors integration)
set_tests_properties(cli.next_fastgwa.artifacts PROPERTIES TIMEOUT 1800)
set_tests_properties(cli.next_fastgwa.errors PROPERTIES TIMEOUT 600)
if(LINUX)
    # MCREML seeds its Monte Carlo vectors from system_clock::now(). Pin that
    # external seed for genuine old/new byte differentials without changing it.
    # Pass the library path instead of overwriting LD_PRELOAD, which would
    # remove the ASan runtime under the sanitizer gate.
    set_tests_properties(cli.next_fastgwa.artifacts PROPERTIES
        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1;GCTA_TEST_SYSTEM_CLOCK_LIBRARY=$<TARGET_FILE:gcta_test_system_clock>")
endif()

gcta_add_regression_test(cli.next_ld.artifacts test_new_ld_cli.py artifacts integration)
gcta_add_regression_test(cli.next_ld.errors test_new_ld_cli.py errors integration)
set_tests_properties(cli.next_ld.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.next_ld.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.next_blup_snp.artifacts test_new_blup_snp_cli.py artifacts integration)
gcta_add_regression_test(cli.next_blup_snp.errors test_new_blup_snp_cli.py errors integration)
set_tests_properties(cli.next_blup_snp.artifacts PROPERTIES TIMEOUT 300)
set_tests_properties(cli.next_blup_snp.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.next_simu.artifacts test_new_simulation_cli.py artifacts integration)
gcta_add_regression_test(cli.next_simu.errors test_new_simulation_cli.py errors integration)
set_tests_properties(cli.next_simu.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.next_simu.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.next_hapmap_distance.artifacts test_new_hapmap_distance_cli.py artifacts integration)
gcta_add_regression_test(cli.next_hapmap_distance.errors test_new_hapmap_distance_cli.py errors integration)
set_tests_properties(cli.next_hapmap_distance.artifacts PROPERTIES TIMEOUT 300)
set_tests_properties(cli.next_hapmap_distance.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.next_mr.artifacts test_new_mr_cli.py artifacts integration)
gcta_add_regression_test(cli.next_mr.errors test_new_mr_cli.py errors integration)
set_tests_properties(cli.next_mr.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.next_mr.errors PROPERTIES TIMEOUT 300)

gcta_add_regression_test(cli.next_eqtl.artifacts test_new_eqtl_cli.py artifacts integration)
gcta_add_regression_test(cli.next_eqtl.errors test_new_eqtl_cli.py errors integration)
set_tests_properties(cli.next_eqtl.artifacts PROPERTIES TIMEOUT 600)
set_tests_properties(cli.next_eqtl.errors PROPERTIES TIMEOUT 300)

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

gcta_add_unit_test(analysis.reml_branch_edges reml_branch_edges_test
    LIBRARIES remlbending remlconstraints remldesign remlinformation remlinitialization
        remlprediction remlresidual remlsamplelayout withinfamilyreml logger Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

foreach(scenario IN ITEMS
    option_conflicts suppression_warnings legacy_filters dosage_filters two_datasets legacy_dispatch)
    gcta_add_regression_test(cli.matrix.${scenario} test_cli_matrix.py ${scenario} integration)
endforeach()

foreach(scenario IN ITEMS
    psam_layouts pheno_errors sex_filter covar_errors covar_headers test_covar_without_data)
    gcta_add_regression_test(pheno.matrix.${scenario} test_pheno_covar_matrix.py ${scenario} integration)
endforeach()

gcta_add_regression_test(workflow.pcadjust_qc test_pcadjust_matrix.py nonfatal_qc integration)
gcta_add_regression_test(workflow.pcadjust_negative_variance test_pcadjust_matrix.py negative_variance integration)
gcta_add_regression_test(error.pcadjust_missing_metafile test_pcadjust_matrix.py missing_metafile integration)
gcta_add_regression_test(workflow.pcadjust_repeatability test_pcadjust_matrix.py repeatability integration)

gcta_add_regression_test(workflow.pca_loading_ref_allele test_pca_matrix.py pc_loading_ref_allele integration)
gcta_add_regression_test(workflow.project_loading_allele_swap test_pca_matrix.py project_allele_swap integration)
gcta_add_regression_test(error.project_loading_too_many test_pca_matrix.py project_too_many integration)

gcta_add_regression_test(analysis.fst_three_populations test_population_matrix.py fst_three_populations integration)
gcta_add_regression_test(workflow.paa_allele_table test_population_matrix.py paa_allele_table integration)
gcta_add_regression_test(workflow.hapmap_distance_edges test_population_matrix.py distance_edges integration)

gcta_add_regression_test(analysis.ld_secondary_blocks test_ld_matrix.py spread_secondary integration)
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

gcta_add_unit_test(data.pheno_covar_internal pheno_covar_internal_test
    LIBRARIES covar pheno logger optionfile vector_utils statlib
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

foreach(scenario IN ITEMS
    bgen_index_corrupt bgen_header_variants format_edges ref_allele_edges chromosome_filters pvar_edges)
    gcta_add_regression_test(analysis.marker_matrix.${scenario} test_marker_matrix.py ${scenario} integration)
endforeach()

gcta_add_regression_test(analysis.grm_matrix.operations test_grm_matrix.py grm_operations integration)
gcta_add_regression_test(analysis.grm_matrix.errors test_grm_matrix.py grm_errors integration)
gcta_add_regression_test(analysis.grm_matrix.manipulation_errors test_grm_matrix.py grm_manipulation_errors integration)

foreach(scenario IN ITEMS
    legacy_updates legacy_filters legacy_dosage_edges legacy_multifile_edges subpopulation_edges)
    gcta_add_regression_test(analysis.genotype_matrix.${scenario} test_genotype_matrix.py ${scenario} integration)
endforeach()

gcta_add_regression_test(analysis.geno_matrix.option_errors test_geno_matrix.py option_errors integration)

foreach(scenario IN ITEMS
    vg_estimators grammar_features error_paths binary_features burden_features)
    gcta_add_regression_test(analysis.fastgwa_matrix.${scenario} test_fastgwa_matrix.py ${scenario} integration)
endforeach()

# Independent numerical oracles for flags that previously had only a baseline comparison.
gcta_add_regression_test(analysis.pca_oracle test_pca_oracle.py pca unit)
gcta_add_regression_test(analysis.prevalence_oracle.univariate test_prevalence_oracle.py univariate unit)
gcta_add_regression_test(analysis.prevalence_oracle.bivariate test_prevalence_oracle.py bivariate unit)
gcta_add_regression_test(analysis.mlma_oracle.mlma test_mlma_oracle.py mlma unit)
gcta_add_regression_test(analysis.mlma_oracle.subtract test_mlma_oracle.py subtract unit)
gcta_add_regression_test(analysis.mlma_oracle.no_adjust test_mlma_oracle.py no_adjust unit)
gcta_add_regression_test(analysis.mlma_oracle.no_preadj test_mlma_oracle.py no_preadj unit)
gcta_add_regression_test(analysis.reml_grid.univariate test_reml_grid_oracle.py univariate unit)
gcta_add_regression_test(analysis.reml_grid.no_constrain test_reml_grid_oracle.py no_constrain unit)
gcta_add_regression_test(analysis.reml_grid.bivariate test_reml_grid_oracle.py bivariate unit)
gcta_add_regression_test(analysis.reml_grid.allow_no_converge test_reml_grid_oracle.py allow_no_converge unit)
gcta_add_regression_test(analysis.fastgwa_oracle.lr test_fastgwa_oracle.py lr unit)
gcta_add_regression_test(analysis.fastgwa_oracle.mlm test_fastgwa_oracle.py mlm unit)
gcta_add_regression_test(analysis.fastgwa_oracle.exact test_fastgwa_oracle.py exact unit)
gcta_add_regression_test(analysis.ld_oracle.score test_ld_oracle.py score unit)
gcta_add_regression_test(analysis.ld_oracle.score_cutoff test_ld_oracle.py score_cutoff unit)
gcta_add_regression_test(analysis.ld_oracle.score_adjusted test_ld_oracle.py score_adjusted unit)
gcta_add_regression_test(analysis.ld_oracle.pruning test_ld_oracle.py pruning unit)
gcta_add_regression_test(analysis.ld_oracle.ld_i test_ld_oracle.py ld_i unit)
gcta_add_regression_test(analysis.grm_cutoff_oracle test_grm_cutoff_oracle.py cutoff unit)

# Exhaustive subcommand translation and flag error matrices.
gcta_add_unit_test(cli.subcommand_matrix subcommand_matrix_test LIBRARIES subcommand legacyoptionspec optionspec)

foreach(family IN ITEMS general data grm reml mlma cojo bat ld population simulation v2)
    gcta_add_regression_test(cli.flag_error.${family} test_flag_error_matrix.py ${family} integration)
endforeach()

# Compressed output must not depend on how the data is chunked or scheduled.
gcta_add_unit_test(infra.zfstream_determinism zfstream_determinism_test
    LIBRARIES zfstream Threads::Threads)
