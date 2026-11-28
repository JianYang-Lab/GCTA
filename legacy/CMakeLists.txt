SET(CMAKE_INCLUDE_CURRENT_DIR ON)

file(GLOB SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")

add_library(mainV1 ${SOURCES})
target_link_libraries(mainV1 remlbending remlinversion remlsummary)
target_link_libraries(remlinversion remlbending logger)
