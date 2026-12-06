# Project target creation and the per-source link graph. Included from the
# root CMakeLists.txt after GCTAPlatform.cmake; target names, source
# membership and link argument order are unchanged from the original
# CMakeLists.txt.

set(COMMON_INCLUDES ${CMAKE_SOURCE_DIR}/include)
set(MAIN_SOURCE "${CMAKE_SOURCE_DIR}/src/main.cpp")

file(GLOB_RECURSE SRCS CONFIGURE_DEPENDS "${CMAKE_SOURCE_DIR}/src/*.cpp")
list(REMOVE_ITEM SRCS "${MAIN_SOURCE}")
# The linalg operator sources build as the explicit gcta_linalg and
# gcta_linalg_cpu targets below instead of one library per source file.
list(FILTER SRCS EXCLUDE REGEX "${CMAKE_SOURCE_DIR}/src/linalg/")
list(APPEND SRCS "${CMAKE_SOURCE_DIR}/src/analysis/fastbat/acat.c")

set(GCTA_LIBS "")
foreach(lib_src ${SRCS})
    get_filename_component(file_name "${lib_src}" NAME_WE)
    string(TOLOWER ${file_name} lib_name)
    add_library(${lib_name} "${lib_src}")
    gcta_enable_project_warnings(${lib_name})

    target_include_directories(${lib_name} PUBLIC
        ${COMMON_INCLUDES}
        ${MKL_INCLUDE}
        # PLINK2.0 pgen library.
        "${CMAKE_SOURCE_DIR}/third_party/plink-ng/2.0/include"
        "${CMAKE_SOURCE_DIR}/third_party/plink-ng/2.0/simde")

    target_link_libraries(${lib_name}
        Boost::algorithm Boost::math Boost::crc
        Eigen3::Eigen
        Spectra
        sqlite3)

    if(LINUX)
        target_link_libraries(${lib_name} gcta::math_abi)
    endif()

    list(APPEND GCTA_LIBS ${lib_name})
endforeach(lib_src)

target_link_libraries(logger spdlog::spdlog_header_only)
target_link_libraries(numeric_backend logger)
target_link_libraries(optionfile logger)
target_link_libraries(file_utils logger)
target_link_libraries(matrix_inverse logger)
target_link_libraries(statlib logger)
target_link_libraries(pheno logger optionfile vector_utils)
target_link_libraries(marker logger optionfile vector_utils)
target_link_libraries(bgenpayload logger zlib libzstd)
target_link_libraries(bgenvariant bgenpayload logger)
target_link_libraries(rawillumina logger)
target_link_libraries(dosagemap logger idlist string_utils)
target_link_libraries(bimfile string_utils)
target_link_libraries(plinkwriter logger)
target_link_libraries(genotypetextwriter logger zfstream)
target_link_libraries(genotypedata
    population remldesign remlinput remlsamplelayout snpblup cojo associationsummary string_utils
    distributions genotypematrix genotypevector idmap multifilemerge snpfilter snpset annotationfile
    bedfile bimfile dosagemap famfile genotypetextwriter idlist plinkwriter logger vector_utils zfstream)
target_link_libraries(genotypegrm genotypedata densegrm grmmanipulation grmmerge logger)
target_link_libraries(genotypemkl genotypedata mlmagenotype mlmagrm logger)
target_link_libraries(genotypesummary
    genotypedata cojo associationsummary distributions logger statlib string_utils)
target_link_libraries(densegrm logger zfstream)
target_link_libraries(geno pheno marker logger threadpool optionfile bgenvariant)
target_link_libraries(covar pheno logger optionfile vector_utils statlib)
target_link_libraries(grm geno logger numeric_backend optionfile file_utils vector_utils)
target_link_libraries(he logger statlib)
target_link_libraries(geneticdistance logger string_utils)
target_link_libraries(cojo distributions logger Eigen3::Eigen statlib)
target_link_libraries(pcadjust statlib)
target_link_libraries(gwassimulation logger string_utils Eigen3::Eigen statlib)
target_link_libraries(gwassimulationworkflow genotypedata gwassimulation random_normal logger string_utils)
target_link_libraries(hebivariate distributions logger Eigen3::Eigen string_utils)
target_link_libraries(heregression distributions logger Eigen3::Eigen)
target_link_libraries(heanalysis
    grmmerge remlinput remlsamplelayout hebivariate heregression idlist idmap string_utils logger)
target_link_libraries(bivariateremlworkflow
    annotationfile bivariatereml densegrm grmmanipulation grmmerge idlist idmap remlanalysis
    remlcasecontrol remlcomponentnames remldesign remlinput remlsamplelayout string_utils logger)
target_link_libraries(univariateremlworkflow
    annotationfile densegrm grmalignment grmmanipulation grmmerge idlist idmap remlanalysis remlbending
    remlcasecontrol remlcomponentnames remldesign remldiagonal remlenvironment remlinput
    remlreducedmodel remlresidual remlsamplelayout withinfamilyreml string_utils logger)
target_link_libraries(grmpruning logger)
target_link_libraries(grmalignment logger densegrm grmmerge idmap string_utils)
target_link_libraries(grmbuilder logger densegrm gcta_linalg_cpu)
# The SYRK product is a build-time choice of the GRM builder alone: the
# definition stays PRIVATE so no other target, legacy or typed, sees it.
target_compile_definitions(grmbuilder PRIVATE $<$<BOOL:${GCTA_GRM_SYRK}>:GCTA_GRM_SYRK>)
target_link_libraries(grmconstructionworkflow genotypedata grmbuilder logger)
target_link_libraries(grmmanipulation Eigen3::Eigen)
target_link_libraries(grmworkflow
    annotationfile densegrm grmmanipulation grmmerge grmpruning idlist idmap logger pca)
target_link_libraries(linearregression distributions logger Eigen3::Eigen)
target_link_libraries(mlma distributions logger Eigen3::Eigen)
target_link_libraries(mlmaloco mlma)
target_link_libraries(mlmaworkflow
    genotypedata genotypegrm genotypemkl mlma mlmaloco remlanalysis remlcomponentnames remldesign
    remlinput remlsamplelayout withinfamilyreml grmalignment remlenvironment logger string_utils)
target_link_libraries(mlmagenotype logger)
target_link_libraries(mlmagrm logger)
target_link_libraries(mbat sbat distributions logger Eigen3::Eigen)
target_link_libraries(ldmax ldscore logger Eigen3::Eigen)
target_link_libraries(ldmultiscore ldscore logger Eigen3::Eigen)
target_link_libraries(ldregion ldscore logger Eigen3::Eigen)
target_link_libraries(ldpruning logger)
target_link_libraries(ldscore logger Eigen3::Eigen)
target_link_libraries(ldsearch linearregression logger statlib)
target_link_libraries(ldworkflow
    genotypedata genotypemkl grmmerge ldmax ldmultiscore ldpruning ldregion ldscore ldsearch
    snpset logger string_utils)
target_link_libraries(snpblup logger Eigen3::Eigen string_utils)
target_link_libraries(snpblupworkflow genotypedata snpblup logger)
target_link_libraries(cojoworkflow genotypedata genotypesummary cojo sblup logger)
target_link_libraries(sbatworkflow genotypedata genotypesummary sbat logger)
target_link_libraries(mbatworkflow genotypedata genotypesummary mbat logger)
target_link_libraries(pcadjustworkflow genotypedata pcadjust summaryfile summarydata logger)
target_link_libraries(sblup logger Eigen3::Eigen)
target_link_libraries(sbat distributions logger Eigen3::Eigen string_utils)
target_link_libraries(withinfamilyreml logger Eigen3::Eigen)
target_link_libraries(grmconversion logger densegrm grmmerge)
target_link_libraries(grmmerge logger densegrm idmap string_utils)
target_link_libraries(pca logger)
target_link_libraries(pcaloading logger)
target_link_libraries(pcprojectworkflow
    genotypedata pcaloading projectloading remlsamplelayout logger)
target_link_libraries(projectloading logger)
target_link_libraries(population logger)
target_link_libraries(populationworkflow genotypedata population remldesign)
target_link_libraries(spa statlib)
target_link_libraries(distributions logger dcdflib statlib)
target_link_libraries(sparsegrm pheno logger vector_utils)
target_link_libraries(fastfam
    covar geno marker pheno logger optionfile statlib vector_utils he spa sparsegrm)
target_link_libraries(ld geno logger statlib string_utils vector_utils)
target_link_libraries(expressiondata logger)
target_link_libraries(zfstream zlib)
target_link_libraries(relationshipio logger zlib)
target_link_libraries(erm expressiondata relationshipio)
target_link_libraries(ecojo expressiondata matrix_inverse statlib)
target_link_libraries(referencedata geno marker pheno logger)
target_link_libraries(summarydata logger statlib)
target_link_libraries(summaryfile logger string_utils statlib)
target_link_libraries(annotationfile logger)
target_link_libraries(multifilemerge logger string_utils)
target_link_libraries(associationsummary logger)
target_link_libraries(bivariatereml remlsamplelayout remlbending logger)
target_link_libraries(remlcasecontrol logger statlib)
target_link_libraries(remlsamplelayout logger)
target_link_libraries(remlbending logger)
target_link_libraries(remldesign logger)
target_link_libraries(remldiagonal logger)
target_link_libraries(remlenvironment remldesign logger)
target_link_libraries(remlinversion remlbending logger)
target_link_libraries(remlinformation logger)
target_link_libraries(remlinitialization logger)
target_link_libraries(remlinput logger string_utils)
target_link_libraries(remlfixedcorrelation remloptimizer bivariatereml logger)
target_link_libraries(remlreducedmodel remloptimizer remlinitialization logger)
target_link_libraries(remlreport remlsummary bivariatereml liabilityscale distributions logger)
target_link_libraries(remlprediction logger)
target_link_libraries(remlupdates remlinformation)
target_link_libraries(remloptimizer
    remlconstraints remlinformation remlinversion remlupdates bivariatereml withinfamilyreml
    logger)
target_link_libraries(remlanalysis
    remlinitialization remloptimizer remlreducedmodel remlfixedcorrelation remlprediction
    remlsummary remlreport remlinversion bivariatereml logger)

add_executable(gcta64 ${MAIN_SOURCE})
gcta_enable_project_warnings(gcta64)

add_subdirectory(third_party)
target_link_libraries(sharedloader genotypedata nextoptions logger)
target_link_libraries(typedrunners
    batcli blupsnpcli cojocli datacli eqtlcli fastgwacli grmcli hapmapdistancecli hecli ldcli
    mlmacli mrcli populationcli remlcli simulationcli nextoptions optionfile sharedloader
    acat bivariateremlworkflow cojoworkflow covar ecojo erm fastfam geneticdistance geno
    genotypedata gsmr grm grmalignment grmconstructionworkflow grmconversion grmmerge grmworkflow
    gwassimulationworkflow heanalysis ld ldworkflow mbatworkflow mlmaworkflow mtcojo
    pcadjustworkflow pcprojectworkflow populationworkflow rawillumina sbatworkflow snpblupworkflow
    univariateremlworkflow marker pheno logger memory_info numeric_backend random_normal)
target_link_libraries(cojocli CLI11::CLI11 nextoptions)
target_link_libraries(datacli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(grmcli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(populationcli CLI11::CLI11 nextoptions)
target_link_libraries(batcli CLI11::CLI11 nextoptions)
target_link_libraries(hapmapdistancecli CLI11::CLI11 nextoptions)
target_link_libraries(ldcli CLI11::CLI11 nextoptions)
target_link_libraries(blupsnpcli CLI11::CLI11 nextoptions)
target_link_libraries(simulationcli CLI11::CLI11 nextoptions)
target_link_libraries(remloptions CLI11::CLI11 nextoptions)
target_link_libraries(remlcli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(hecli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(mlmacli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(fastgwacli CLI11::CLI11 nextoptions remloptions)
target_link_libraries(mrcli CLI11::CLI11 nextoptions mroptions)
target_link_libraries(eqtlcli CLI11::CLI11 nextoptions erm ecojo)
# run_next_* entry points are implemented in typedrunners; the cli headers
# stay direct for what nextcli includes.
target_link_libraries(nextcli cojocli datacli grmcli populationcli batcli remlcli hecli mlmacli fastgwacli ldcli simulationcli hapmapdistancecli mrcli eqtlcli blupsnpcli logger typedrunners)
target_link_libraries(nextoptions CLI11::CLI11)
target_link_libraries(mroptions logger)
target_link_libraries(mtcojo mroptions summarydata referencedata distributions statlib zfstream)
target_link_libraries(gsmr mroptions mtcojo zfstream)

set(GCTA_TARGETS gcta64 ${GCTA_LIBS})
function(targets_includes targets include_dir)
    foreach(target IN LISTS ${targets})
        target_include_directories(${target} PRIVATE ${include_dir})
    endforeach()
endfunction()

targets_includes(GCTA_TARGETS ${zstd_SOURCE_DIR}/lib)
targets_includes(GCTA_TARGETS ${zlib_SOURCE_DIR})
targets_includes(GCTA_TARGETS ${zlib_BINARY_DIR})

if(NOT WIN32)
    targets_includes(GCTA_TARGETS ${GSL_INCLUDE_DIRS})
endif()

if(APPLE)
    gcta_platform_apple_post_targets(GCTA_TARGETS)
endif()

target_include_directories(gcta64 PRIVATE
    ${COMMON_INCLUDES}
    ${MKL_INCLUDE})

target_include_directories(Pgenlib PRIVATE ${zlib_SOURCE_DIR} ${zlib_BINARY_DIR})

target_link_libraries(gcta64
    ${GCTA_LIBS} Pgenlib sqlite3 libzstd Threads::Threads zlib ${CMAKE_DL_LIBS})

if(NOT APPLE)
    target_link_libraries(gcta64 gcta::math_abi)
endif()

if(NOT WIN32)
    target_link_libraries(gcta64 GSL::gsl)
endif()
