cmake_minimum_required(VERSION 3.27)

list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR})

find_package(GMP REQUIRED)
find_package(msolve REQUIRED)
find_package(jsoncpp REQUIRED)

add_library(test_dependencies INTERFACE)
target_link_libraries(test_dependencies INTERFACE GMP msolve jsoncpp_lib)
