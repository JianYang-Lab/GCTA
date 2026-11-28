SET(CMAKE_INCLUDE_CURRENT_DIR ON)

file(GLOB SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")

add_library(mainV1 ${SOURCES})
target_link_libraries(mainV1 bivariatereml remlbending remlinversion remlsummary remlinformation remlupdates remlinitialization remlconstraints remloptimizer remlprediction liabilityscale)
target_link_libraries(bivariatereml remlbending logger)
target_link_libraries(remlinversion remlbending logger)
target_link_libraries(remlinformation logger)
target_link_libraries(remlinitialization logger)
target_link_libraries(remlupdates remlinformation)
target_link_libraries(remloptimizer remlconstraints remlinformation remlinversion remlupdates bivariatereml withinfamilyreml logger)
