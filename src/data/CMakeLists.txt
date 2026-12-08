# gcta_data: data formats, the pure individual helpers, Pheno/Marker/Covar
# and the summary-statistics module. The legacy per-source targets
# (genotypedata, genotypegrm, genotypemkl, genotypesummary, geno,
# referencedata) stay separate targets: their upward and native edges
# (GenotypeData state shared by the legacy drivers, GRM/MKL/summary
# variants, the Geno reader with its Pgen/OpenMP access, the reference-
# genotype loader) would otherwise fold unrelated members into every
# consumer, and folding ReferenceData into gcta_data would close a cycle:
# ReferenceData constructs Geno while Geno consumes Pheno/Marker. The
# boundary is one-way — geno -> gcta_data — and referencedata sits above
# both, keeping the declared module graph acyclic without relying on
# repeated static archives.

gcta_add_module(gcta_data SOURCES
    individual/Covar.cpp
    individual/formats/AnnotationFile.cpp
    individual/formats/BedFile.cpp
    individual/formats/BgenPayload.cpp
    individual/formats/BgenVariant.cpp
    individual/formats/BimFile.cpp
    individual/formats/DosageMap.cpp
    individual/formats/FamFile.cpp
    individual/formats/GenotypeTextWriter.cpp
    individual/formats/IdList.cpp
    individual/formats/PlinkWriter.cpp
    individual/formats/RawIllumina.cpp
    individual/GenotypeMatrix.cpp
    individual/GenotypeVector.cpp
    individual/IdMap.cpp
    individual/Marker.cpp
    individual/MultiFileMerge.cpp
    individual/Pheno.cpp
    individual/RelationshipIO.cpp
    individual/SnpFilter.cpp
    individual/SnpSet.cpp
    summary/AssociationSummary.cpp
    summary/SummaryData.cpp
    summary/SummaryFile.cpp)

target_link_libraries(gcta_data gcta_infra gcta_stat zlib libzstd
    Boost::crc sqlite3)

add_library(gcta::data ALIAS gcta_data)

# Legacy per-source targets kept out of gcta_data (see comment above).
gcta_add_module(geno SOURCES individual/Geno.cpp)
# Geno.cpp includes PgenReader.h through its source-root-relative path and
# the PLINK2 headers the reader pulls in; keep that reader surface private to
# this target instead of exposing it to every module consumer.
target_include_directories(geno PRIVATE
    ${CMAKE_SOURCE_DIR}
    "${CMAKE_SOURCE_DIR}/third_party/plink-ng/2.0/include"
    "${CMAKE_SOURCE_DIR}/third_party/plink-ng/2.0/simde")
# PgenReader symbols are referenced only here; declaring the dependency on
# geno places the static Pgenlib archive after geno's members on every link
# line, as the former per-source layout did.
target_link_libraries(geno gcta_data gcta_infra Pgenlib)

gcta_add_module(referencedata SOURCES individual/ReferenceData.cpp)
# ReferenceData constructs Geno and reads Pheno/Marker, so it sits above
# both data modules; nothing below depends on it.
target_link_libraries(referencedata geno gcta_data gcta_infra)

gcta_add_module(genotypedata SOURCES individual/GenotypeData.cpp)
target_link_libraries(genotypedata
    gcta_analysis_cojo gcta_analysis_population gcta_analysis_reml
    gcta_data gcta_stat gcta_infra)

gcta_add_module(genotypegrm SOURCES individual/GenotypeGRM.cpp)
target_link_libraries(genotypegrm genotypedata gcta_analysis_grm gcta_infra)

gcta_add_module(genotypemkl SOURCES individual/GenotypeMKL.cpp)
target_link_libraries(genotypemkl genotypedata gcta_analysis_mlma gcta_infra)

gcta_add_module(genotypesummary SOURCES individual/GenotypeSummary.cpp)
target_link_libraries(genotypesummary
    genotypedata gcta_analysis_cojo gcta_data gcta_stat gcta_infra)
