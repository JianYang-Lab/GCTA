# Unit tests: single-source executables registered through gcta_add_unit_test
# (SOURCE selects a tests/backend/<backend>/ file for the GPU suites) plus the
# thread-count and edge variants. Included from tests/CMakeLists.txt;
# unit registration order relative to the regression groups carries no
# behavior, so the groups are kept whole. Former per-source library names are
# folded to their module targets (gcta_infra, gcta_data, gcta_stat,
# gcta_analysis_<family>, gcta_workflows, gcta_cli); the six legacy targets
# (geno, referencedata, genotypedata, genotypegrm, genotypemkl, genotypesummary)
# and the third-party targets keep their names. Static archives still pull
# only the members a focused test references.

gcta_add_unit_test(data.association_summary association_summary_test
    LIBRARIES gcta_data gcta_infra)

gcta_add_unit_test(data.snp_set snp_set_test LIBRARIES gcta_data)

# AsyncBuffer allocates through infra::aligned_alloc, whose per-OS
# implementation lives in gcta_infra.
gcta_add_unit_test(async.buffer async_buffer_test LIBRARIES Threads::Threads gcta_infra)

gcta_add_unit_test(infra.number_parsing number_parsing_test LIBRARIES gcta_infra)

gcta_add_unit_test(geno.lifecycle geno_lifecycle_test
    LIBRARIES geno Pgenlib sqlite3 libzstd Threads::Threads zlib OpenMP::OpenMP_CXX
        ${CMAKE_DL_LIBS}
    ARGS "${GCTA_TEST_DATA}/gcta_legacy/toy"
    PLATFORM linux)

gcta_add_unit_test(bgen.payload bgen_payload_test
    LIBRARIES gcta_data
    PLATFORM unix)

gcta_add_unit_test(analysis.he he_test LIBRARIES gcta_analysis_he MATH)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    add_test(NAME analysis.he.perturbed COMMAND he_test)
    set_tests_properties(analysis.he.perturbed PROPERTIES

        LABELS "unit;platform-linux" TIMEOUT 120 ENVIRONMENT "MALLOC_PERTURB_=165")
endif()

gcta_add_unit_test(analysis.spa spa_test LIBRARIES gcta_analysis_fastbat MATH)

gcta_add_unit_test(analysis.sparse_grm sparse_grm_test
    LIBRARIES gcta_analysis_grm
    PLATFORM unix)

gcta_add_unit_test(analysis.grm_modules grm_modules_test
    LIBRARIES gcta_analysis_pca gcta_analysis_grm gcta_infra gcta_linalg gcta_linalg_cpu Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.snp_blup snp_blup_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.gwas_simulation gwas_simulation_test
    LIBRARIES gcta_analysis_simulation gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

gcta_add_unit_test(analysis.ld_score ld_score_test
    LIBRARIES gcta_analysis_ld gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.ld_region ld_region_test
    LIBRARIES gcta_analysis_ld gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

gcta_add_unit_test(analysis.ld_max ld_max_test
    LIBRARIES gcta_analysis_ld gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.ld_pruning_legacy ld_pruning_legacy_test
    LIBRARIES gcta_analysis_ld gcta_infra
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.ld_batch ld_batch_test
    LIBRARIES gcta_analysis_ld geno Pgenlib sqlite3 libzstd Threads::Threads zlib OpenMP::OpenMP_CXX
        ${CMAKE_DL_LIBS}
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.within_family_reml within_family_reml_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.reml_bending reml_bending_test LIBRARIES gcta_analysis_reml MATH)

gcta_add_unit_test(analysis.reml_bending_components reml_bending_components_test
    LIBRARIES gcta_analysis_reml
    MATH)

gcta_add_unit_test(analysis.reml_component_names reml_component_names_test
    LIBRARIES gcta_analysis_reml)

gcta_add_unit_test(analysis.reml_inversion reml_inversion_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.bivariate_reml bivariate_reml_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.bivariate_reml.threads COMMAND bivariate_reml_test)
set_tests_properties(analysis.bivariate_reml.threads PROPERTIES

    LABELS "unit;platform-shared" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4")

gcta_add_unit_test(analysis.reml_summary reml_summary_test LIBRARIES gcta_analysis_reml Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_report reml_report_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH
    PLATFORM unix)

gcta_add_unit_test(analysis.reml_design reml_design_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_environment reml_environment_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    PLATFORM unix)

gcta_add_unit_test(analysis.reml_input reml_input_test
    LIBRARIES gcta_analysis_reml gcta_infra
    PLATFORM unix)

gcta_add_unit_test(analysis.reml_case_control reml_case_control_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    PLATFORM unix)

gcta_add_unit_test(analysis.reml_sample_layout reml_sample_layout_test
    LIBRARIES gcta_analysis_reml Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_bivariate_layout reml_bivariate_layout_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_residual reml_residual_test LIBRARIES gcta_analysis_reml Eigen3::Eigen)

gcta_add_unit_test(analysis.reml_diagonal reml_diagonal_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.reml_diagonal.threads COMMAND reml_diagonal_test)
set_tests_properties(analysis.reml_diagonal.threads PROPERTIES

    LABELS "unit;platform-shared" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4")

gcta_add_unit_test(analysis.reml_prediction reml_prediction_test
    LIBRARIES gcta_analysis_reml Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.reml_prediction_io reml_prediction_io_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

gcta_add_unit_test(analysis.reml_reduced_model reml_reduced_model_test
    LIBRARIES gcta_analysis_reml Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.reml_analysis reml_analysis_test
    LIBRARIES gcta_analysis_reml gcta_stat gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.reml_component_selection reml_component_selection_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

gcta_add_unit_test(analysis.reml_fixed_correlation reml_fixed_correlation_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.liability_scale liability_scale_test
    LIBRARIES gcta_stat Boost::math)

gcta_add_unit_test(analysis.reml_information reml_information_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_updates reml_updates_test
    LIBRARIES gcta_analysis_reml Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_initialization reml_initialization_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_constraints reml_constraints_test
    LIBRARIES gcta_analysis_reml Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_optimizer reml_optimizer_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.he_regression he_regression_test
    LIBRARIES gcta_analysis_he gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.he_bivariate_layout he_bivariate_layout_test
    LIBRARIES gcta_analysis_he gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

gcta_add_unit_test(analysis.he_grm_input he_grm_input_test
    LIBRARIES gcta_analysis_he gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

gcta_add_unit_test(analysis.mlma mlma_test
    LIBRARIES gcta_analysis_mlma gcta_analysis_grm gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.mlma.threads COMMAND mlma_test)
set_tests_properties(analysis.mlma.threads PROPERTIES

    LABELS "unit;platform-shared" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4;MKL_NUM_THREADS=4;VECLIB_MAXIMUM_THREADS=4")

gcta_add_unit_test(analysis.mlma_lu mlma_lu_test
    LIBRARIES gcta_analysis_mlma gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.mlma_genotype mlma_genotype_test
    LIBRARIES gcta_analysis_mlma gcta_infra
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.mlma_genotype.threads COMMAND mlma_genotype_test)
set_tests_properties(analysis.mlma_genotype.threads PROPERTIES

    LABELS "unit;platform-shared" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4")

gcta_add_unit_test(analysis.mlma_grm mlma_grm_test
    LIBRARIES gcta_analysis_mlma gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.mlma_grm.threads COMMAND mlma_grm_test)
set_tests_properties(analysis.mlma_grm.threads PROPERTIES

    LABELS "unit;platform-shared" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4")

gcta_add_unit_test(analysis.mlma_loco mlma_loco_test
    LIBRARIES gcta_analysis_mlma gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.grm_alignment_matrix grm_alignment_matrix_test
    LIBRARIES gcta_analysis_grm gcta_infra Eigen3::Eigen
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.grm_alignment_matrix.threads COMMAND grm_alignment_matrix_test)
set_tests_properties(analysis.grm_alignment_matrix.threads PROPERTIES

    LABELS "unit;platform-shared" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4")

gcta_add_unit_test(analysis.cojo cojo_test
    LIBRARIES gcta_analysis_cojo gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.pc_adjust pc_adjust_test
    LIBRARIES gcta_analysis_pca gcta_stat Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.pca_loading pca_loading_test
    LIBRARIES gcta_analysis_pca gcta_infra Eigen3::Eigen
    MATH
    PLATFORM unix)

gcta_add_unit_test(analysis.sblup sblup_test
    LIBRARIES gcta_analysis_cojo gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(NAME analysis.sblup.threads COMMAND sblup_test)
set_tests_properties(analysis.sblup.threads PROPERTIES

    LABELS "unit;platform-shared" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4")

gcta_add_unit_test(analysis.mbat mbat_test
    LIBRARIES gcta_analysis_fastbat gcta_infra
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

gcta_add_unit_test(analysis.sbat sbat_test
    LIBRARIES gcta_analysis_fastbat gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

gcta_add_unit_test(analysis.population population_test LIBRARIES gcta_analysis_population)

gcta_add_unit_test(analysis.dosage_map dosage_map_test
    LIBRARIES gcta_data gcta_infra
    MATH
    PLATFORM unix)

gcta_add_unit_test(analysis.id_list id_list_test LIBRARIES gcta_data)

gcta_add_unit_test(analysis.fam_file fam_file_test LIBRARIES gcta_data)

gcta_add_unit_test(analysis.bim_file bim_file_test LIBRARIES gcta_data)

gcta_add_unit_test(analysis.bed_file bed_file_test LIBRARIES gcta_data)

gcta_add_unit_test(data.bit_row bit_row_test)

gcta_add_unit_test(data.genotype_word_decoder genotype_word_decoder_test)

gcta_add_unit_test(analysis.genotype_vector genotype_vector_test
    LIBRARIES gcta_data Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.genotype_matrix genotype_matrix_test
    LIBRARIES gcta_data Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1")

gcta_add_unit_test(analysis.snp_filter snp_filter_test LIBRARIES gcta_data)

gcta_add_unit_test(analysis.annotation_file annotation_file_test
    LIBRARIES gcta_data gcta_infra
    PLATFORM unix)

gcta_add_unit_test(analysis.multi_file_merge multi_file_merge_test
    LIBRARIES gcta_data
    PLATFORM unix)

gcta_add_unit_test(data.relationship_io relationship_io_test
    LIBRARIES gcta_data gcta_infra Eigen3::Eigen
    PLATFORM unix)

gcta_add_unit_test(analysis.summary_file summary_file_test
    LIBRARIES gcta_data gcta_infra
    MATH
    PLATFORM unix)

gcta_add_unit_test(analysis.summary_data summary_data_test
    LIBRARIES gcta_data zlib Eigen3::Eigen
    MATH)

gcta_add_unit_test(infra.system_info system_info_test
    LIBRARIES gcta_infra
    PLATFORM unix)

gcta_add_unit_test(infra.file_utils file_utils_test
    LIBRARIES gcta_infra
    PLATFORM unix)

gcta_add_unit_test(infra.string_utils string_utils_test LIBRARIES gcta_infra)

gcta_add_unit_test(infra.vector_utils vector_utils_test LIBRARIES gcta_infra gcta_data)

gcta_add_unit_test(infra.memory_info memory_info_test LIBRARIES gcta_infra)

# The memory counters come from the per-OS implementation under src/infra/os/.
gcta_add_unit_test(infra.memory_info.linux memory_info_linux_test
    LIBRARIES gcta_infra
    PLATFORM linux
    SOURCE platform/linux/memory_info_linux_test.cpp)

gcta_add_unit_test(infra.memory_info.macos memory_info_macos_test
    LIBRARIES gcta_infra
    PLATFORM macos
    SOURCE platform/macos/memory_info_macos_test.cpp)

gcta_add_unit_test(cli.cojo_cli cojo_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.data_cli data_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.grm_cli grm_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.grm_input_cli grm_input_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.population_cli population_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.bat_cli bat_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.reml_cli reml_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.he_cli he_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.mlma_cli mlma_cli_test LIBRARIES gcta_cli)
gcta_add_unit_test(cli.mr_cli mr_cli_test LIBRARIES gcta_cli)
gcta_add_unit_test(cli.eqtl_cli eqtl_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.fastgwa_cli fastgwa_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.ld_cli ld_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.blup_snp_cli blup_snp_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.variance_runners variance_runners_test LIBRARIES gcta_cli)

# --cuda-stub runs the CUDA rejection check only when CUDA is linked as a stub.
if(NOT GCTA_ENABLE_CUDA)
    set(device_context_args --cuda-stub)
endif()
gcta_add_unit_test(cli.device_context device_context_test
    LIBRARIES gcta_cli gcta_linalg gcta_infra
    ARGS ${device_context_args})
unset(device_context_args)

gcta_add_unit_test(cli.simulation_cli simulation_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.hapmap_distance_cli hapmap_distance_cli_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.guard cli_guard_test
    LIBRARIES gcta_cli
    PLATFORM unix)

gcta_add_unit_test(cli.legacy_translator legacy_translator_test LIBRARIES gcta_cli)

gcta_add_unit_test(cli.next_cli next_cli_test LIBRARIES gcta_cli)
if(LINUX)
    # run_next pulls the ACAT kernel through gcta_cli; the Linux application
    # root links GSL for the same reason.
    target_link_libraries(next_cli_test GSL::gsl)
endif()

gcta_add_unit_test(matrix.inverse matrix_inverse_test
    LIBRARIES gcta_infra Eigen3::Eigen
    MATH
    LABELS backend backend-${GCTA_MATH_BACKEND})

gcta_add_unit_test(infra.symmetric_eigen symmetric_eigen_test
    LIBRARIES gcta_infra Eigen3::Eigen
    MATH
    LABELS backend backend-${GCTA_MATH_BACKEND})

gcta_add_unit_test(linalg.symmetric_operator symmetric_operator_test
    LIBRARIES gcta_linalg
    MATH)

gcta_add_unit_test(infra.numeric_backend numeric_backend_test
    LIBRARIES gcta_infra OpenMP::OpenMP_CXX
    MATH
    LABELS backend backend-${GCTA_MATH_BACKEND})

# The thread state behind numeric_backend is each backend's own API.
gcta_add_unit_test(infra.numeric_backend.mkl numeric_backend_mkl_test
    LIBRARIES gcta_infra
    MATH
    BACKEND mkl
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1)

gcta_add_unit_test(infra.numeric_backend.accelerate numeric_backend_accelerate_test
    LIBRARIES gcta_infra OpenMP::OpenMP_CXX
    MATH
    BACKEND accelerate
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1)

gcta_add_unit_test(infra.accelerate_index_overflow infra_index_overflow_test
    LIBRARIES gcta_infra Eigen3::Eigen OpenMP::OpenMP_CXX
    MATH
    BACKEND accelerate
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1)

gcta_add_unit_test(infra.sparse_solver sparse_solver_test
    LIBRARIES gcta_infra Eigen3::Eigen OpenMP::OpenMP_CXX
    MATH
    LABELS backend backend-${GCTA_MATH_BACKEND})

gcta_add_unit_test(infra.bit_ops bit_ops_test LIBRARIES gcta_infra)

gcta_add_unit_test(infra.logger logger_test LIBRARIES gcta_infra)

gcta_add_unit_test(infra.random_normal random_normal_test LIBRARIES gcta_infra)

gcta_add_unit_test(analysis.reml_optimizer_edges reml_optimizer_edges_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH
    # run_child() forks after earlier cases initialize OpenMP. The child cannot
    # reuse the parent's libgomp worker barrier; these death tests run serially.
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

gcta_add_unit_test(analysis.reml_report_variants reml_report_variants_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.reml_workflow_edges reml_workflow_edges_test
    LIBRARIES gcta_workflows gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

gcta_add_unit_test(infra.logger_edges logger_edges_test LIBRARIES gcta_infra)

gcta_add_unit_test(cli.option_file_edges option_file_edges_test
    LIBRARIES gcta_infra
    PLATFORM unix)

gcta_add_unit_test(infra.gzip_stream gzip_stream_test
    LIBRARIES gcta_infra
    PLATFORM unix)

gcta_add_unit_test(analysis.math_utils math_utils_test
    LIBRARIES gcta_infra dcdflib gcta_stat Eigen3::Eigen Boost::math
    MATH)

# Coverage-driven edge tests for analysis kernels and data readers.
gcta_add_unit_test(analysis.fastgwa_edges fastgwa_edges_test
    LIBRARIES gcta_analysis_fastgwa gcta_stat gcta_infra Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.grm_edges grm_edges_test
    LIBRARIES genotypegrm gcta_infra Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.marker_edges marker_edges_test
    LIBRARIES gcta_data gcta_infra referencedata Eigen3::Eigen zlib libzstd
    MATH
    PLATFORM unix)

gcta_add_unit_test(analysis.mlma_loco_edges mlma_loco_edges_test
    LIBRARIES gcta_analysis_mlma Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.ld_max_edges ld_max_edges_test
    LIBRARIES gcta_analysis_ld gcta_infra Eigen3::Eigen
    MATH)

gcta_add_unit_test(analysis.snp_filter_edges snp_filter_edges_test LIBRARIES gcta_data)

gcta_add_unit_test(analysis.reml_branch_edges reml_branch_edges_test
    LIBRARIES gcta_analysis_reml gcta_infra Eigen3::Eigen
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

gcta_add_unit_test(data.pheno_covar_internal pheno_covar_internal_test
    LIBRARIES gcta_data gcta_infra gcta_stat
    MATH
    ENVIRONMENT "OMP_NUM_THREADS=1"
    PLATFORM unix)

# The linalg operator library: backend-independent solvers and the CPU folded
# product. The folded kernel parallelizes over OpenMP panels with
# disjoint output rows, so the results must not depend on the thread count.
# The environment entries stay unquoted: the helper's quoted re-expansion would
# escape the separator of a single quoted list into one variable name.
# MKL_NUM_THREADS pins the BLAS thread count on the MKL pairs; macOS needs
# VECLIB_MAXIMUM_THREADS beside it, because Accelerate reads neither it nor
# OMP_NUM_THREADS.
gcta_add_unit_test(linalg.batch_cg batch_cg_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    LABELS backend backend-${GCTA_MATH_BACKEND})

gcta_add_unit_test(linalg.folded_product folded_product_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    LABELS backend backend-${GCTA_MATH_BACKEND})
add_test(NAME linalg.folded_product.threads COMMAND folded_product_test)
set_tests_properties(linalg.folded_product.threads PROPERTIES
    LABELS "unit;platform-shared;backend;backend-${GCTA_MATH_BACKEND}" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")

gcta_add_unit_test(linalg.folded_product.mkl folded_product_mkl_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    BACKEND mkl
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1)

gcta_add_unit_test(linalg.covariate_projector covariate_projector_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    LABELS backend backend-${GCTA_MATH_BACKEND})

# The view/buffer plumbing and the GEMM backend: header-only storage helpers
# plus the link-time GEMM selection, registered against the CPU backend like
# the operator tests above.
gcta_add_unit_test(linalg.buffer_view buffer_view_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1)

gcta_add_unit_test(linalg.gemm gemm_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    LABELS backend backend-${GCTA_MATH_BACKEND})
add_test(NAME linalg.gemm.threads COMMAND gemm_test)
set_tests_properties(linalg.gemm.threads PROPERTIES
    LABELS "unit;platform-shared;backend;backend-${GCTA_MATH_BACKEND}" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")

gcta_add_unit_test(linalg.gemm.mkl gemm_mkl_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    BACKEND mkl
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1)

# The SYRK backend: the same run-time backend dispatch as GEMM. The threads variant
# runs the identical binary with four actual BLAS threads: every check,
# including the bitwise thread-context self-consistency, must hold under a
# threaded BLAS configuration.
gcta_add_unit_test(linalg.syrk syrk_test
    LIBRARIES gcta_linalg gcta_linalg_cpu
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    LABELS backend backend-${GCTA_MATH_BACKEND})
add_test(NAME linalg.syrk.threads COMMAND syrk_test)
set_tests_properties(linalg.syrk.threads PROPERTIES
    LABELS "unit;platform-shared;backend;backend-${GCTA_MATH_BACKEND}" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=4;MKL_NUM_THREADS=4;VECLIB_MAXIMUM_THREADS=4")

# Runtime backend dispatch: validates the ExecutionContext error paths. The
# stub test of a device backend that is not built lives in that backend's
# directory.
gcta_add_unit_test(linalg.dispatch linalg_dispatch_test
    LIBRARIES gcta_linalg
    MATH
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    LABELS backend backend-${GCTA_MATH_BACKEND})
target_include_directories(linalg_dispatch_test PRIVATE "${GCTA_SOURCE_DIR}/src/linalg")
# Metal test initialization skip classifier: runs on every host without needing
# a Metal GPU and never skips itself (no SKIP_RETURN_CODE).
gcta_add_unit_test(linalg.metal.init linalg_metal_init_test
    LIBRARIES gcta_linalg
    MATH
    SOURCE backend/metal/linalg_metal_init_test.cpp
    ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    LABELS backend backend-metal)
# CMake builds exactly one of the two device tests per backend (the operator
# suite or the stub test), mirroring src/linalg/CMakeLists.txt.
if(GCTA_ENABLE_CUDA)
    # CUDA backend operator suite: validates strict-FP32/FP64 GEMM, SYRK (with
    # upper-triangle sentinel protection), device-resident folded apply and
    # BatchCG convergence on an actual CUDA device.
    gcta_add_unit_test(linalg.cuda.operators linalg_cuda_test
        LIBRARIES gcta_linalg
        MATH
        SOURCE backend/cuda/linalg_cuda_test.cpp
        ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
        LABELS gpu backend backend-cuda)
    # 77 is the test's own report of a CUDA-enabled build on a host without a
    # device (the compile-only CI image): a skip, not a failure.
    set_tests_properties(linalg.cuda.operators PROPERTIES SKIP_RETURN_CODE 77)
else()
    # Without CUDA the archive is CudaStub.cpp and every dispatch entry point
    # must fail loudly instead of falling back to CPU.
    gcta_add_unit_test(linalg.cuda.stub linalg_cuda_stub_test
        LIBRARIES gcta_linalg
        MATH
        SOURCE backend/cuda/linalg_cuda_stub_test.cpp
        ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
        LABELS backend backend-cuda)
endif()
if(GCTA_ENABLE_METAL)
    # Apple Metal/MPS operator suite: validates FP32 GEMM, SYRK (with upper-
    # triangle sentinel protection), folded apply + BatchCG, partitioned GRM
    # accumulation, compute_ld_window, and FP64 loud rejections.
    gcta_add_unit_test(linalg.metal.operators linalg_metal_test
        LIBRARIES gcta_linalg
        MATH
        SOURCE backend/metal/linalg_metal_test.cpp
        ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
        PLATFORM macos
        LABELS gpu backend backend-metal)
    # 77 skips cleanly on headless hosts without a Metal GPU.
    set_tests_properties(linalg.metal.operators PROPERTIES SKIP_RETURN_CODE 77)
    target_include_directories(linalg_metal_test PRIVATE "${GCTA_SOURCE_DIR}/src/linalg")
    gcta_add_unit_test(linalg.metal.runtime metal_runtime_test
        LIBRARIES gcta_linalg
        SOURCE backend/metal/metal_runtime_test.mm
        ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
        PLATFORM macos
        LABELS backend backend-metal)
    target_compile_options(metal_runtime_test PRIVATE -fobjc-arc)
    target_include_directories(metal_runtime_test PRIVATE "${GCTA_SOURCE_DIR}/src/linalg/backends/metal")
    # Folded RHS vector cache rebuild: normal width switching and retry after
    # injected shared-buffer allocation failures (Objective-C method swizzling
    # on the test thread, no production fault-injection hooks).
    gcta_add_unit_test(linalg.metal.folded_cache linalg_metal_cache_test
        LIBRARIES gcta_linalg
        MATH
        SOURCE backend/metal/linalg_metal_cache_test.mm
        ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
        PLATFORM macos
        LABELS gpu backend backend-metal)
    set_tests_properties(linalg.metal.folded_cache PROPERTIES SKIP_RETURN_CODE 77)
    target_compile_options(linalg_metal_cache_test PRIVATE -fobjc-arc)
    # GEMM full-size byte-overflow vs allocated-buffer maxBufferLength checks:
    # test-thread-only maxBufferLength getter swizzling, no production hooks.
    gcta_add_unit_test(linalg.metal.gemm_limits linalg_metal_gemm_limits_test
        LIBRARIES gcta_linalg
        MATH
        SOURCE backend/metal/linalg_metal_gemm_limits_test.mm
        ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
        PLATFORM macos
        LABELS gpu backend backend-metal)
    set_tests_properties(linalg.metal.gemm_limits PROPERTIES SKIP_RETURN_CODE 77)
    target_compile_options(linalg_metal_gemm_limits_test PRIVATE -fobjc-arc)
    # Host OpenMP thread-count contract: a test-only libomp interposer dylib
    # observes actual team sizes of Metal host loops under ambient
    # OMP_NUM_THREADS=4 (positive num_threads = exact team size; 0 = max threads).
    add_library(gcta_test_metal_omp_probe SHARED backend/metal/metal_omp_probe.cpp)
    gcta_enable_project_warnings(gcta_test_metal_omp_probe)
    target_link_libraries(gcta_test_metal_omp_probe OpenMP::OpenMP_CXX)
    gcta_add_unit_test(linalg.metal.threads linalg_metal_threads_test
        LIBRARIES gcta_linalg gcta_test_metal_omp_probe OpenMP::OpenMP_CXX
        MATH
        SOURCE backend/metal/linalg_metal_threads_test.cpp
        ENVIRONMENT OMP_NUM_THREADS=4 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
        PLATFORM macos
        LABELS gpu backend backend-metal)
    set_tests_properties(linalg.metal.threads PROPERTIES SKIP_RETURN_CODE 77)
    # Partitioned GRM cross-thread queue order and shared-call serialization on
    # one real Metal accumulator, compared with an independent CPU oracle.
    gcta_add_unit_test(linalg.metal.partitioned_threads linalg_metal_partitioned_threads_test
        LIBRARIES gcta_linalg
        MATH
        SOURCE backend/metal/linalg_metal_partitioned_threads_test.mm
        ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
        PLATFORM macos
        LABELS gpu backend backend-metal)
    set_tests_properties(linalg.metal.partitioned_threads PROPERTIES SKIP_RETURN_CODE 77)
    target_compile_options(linalg_metal_partitioned_threads_test PRIVATE -fobjc-arc)
    # Metal device pool partial-init retry: MTLCopyAllDevices interposition in
    # a test-only shared library plus Objective-C pipeline swizzling on the
    # test thread, no production fault-injection hooks. The same binary also
    # runs with the simulation disarmed so MPS operators execute on genuine
    # devices in a fresh process (the pool caches its selected devices).
    add_library(gcta_test_metal_pool_devices SHARED backend/metal/metal_device_pool_probe.mm)
    gcta_enable_project_warnings(gcta_test_metal_pool_devices)
    target_compile_options(gcta_test_metal_pool_devices PRIVATE -fobjc-arc)
    target_link_libraries(gcta_test_metal_pool_devices PRIVATE ${GCTA_METAL_FRAMEWORK} ${GCTA_FOUNDATION_FRAMEWORK})
    gcta_add_unit_test(linalg.metal.device_pool linalg_metal_device_pool_test
        LIBRARIES gcta_linalg gcta_test_metal_pool_devices
        MATH
        SOURCE backend/metal/linalg_metal_device_pool_test.mm
        ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
        PLATFORM macos
        LABELS gpu backend backend-metal)
    set_tests_properties(linalg.metal.device_pool PROPERTIES SKIP_RETURN_CODE 77)
    target_compile_options(linalg_metal_device_pool_test PRIVATE -fobjc-arc)
    add_test(NAME linalg.metal.device_pool.real COMMAND linalg_metal_device_pool_test --real-devices)
    set_tests_properties(linalg.metal.device_pool.real PROPERTIES
        LABELS "unit;platform-macos;gpu;backend;backend-metal"
        TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
        SKIP_RETURN_CODE 77)
else()
    # Without Metal the archive is MetalStub.cpp and every dispatch entry
    # point must fail loudly instead of falling back to CPU.
    gcta_add_unit_test(linalg.metal.stub linalg_metal_stub_test
        LIBRARIES gcta_linalg
        MATH
        SOURCE backend/metal/linalg_metal_stub_test.cpp
        ENVIRONMENT OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
        LABELS backend backend-metal)
endif()
