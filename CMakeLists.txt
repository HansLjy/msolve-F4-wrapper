cmake_minimum_required(VERSION 3.28)

project(msolve-test)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
add_subdirectory(3rdParty)

add_executable(main main.cc)
target_link_libraries(main test_dependencies)
target_compile_definitions(main PRIVATE EXAMPLE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/examples")
target_compile_options(main PRIVATE -Wall)
