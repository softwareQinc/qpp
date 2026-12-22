# Benchmarks with Catch2
cmake_minimum_required(VERSION 3.30)

project(benchmarks LANGUAGES CXX)

find_package(qpp REQUIRED)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(Catch2 3 QUIET)
if(NOT Catch2_FOUND)
  include(FetchContent)
  message(STATUS "Fetching Catch2...")
  FetchContent_Declare(
    Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG v3.16.1
    GIT_PROGRESS TRUE
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(Catch2)
endif()

# Common benchmark interface
add_library(benchmarks_interface INTERFACE)
target_include_directories(
  benchmarks_interface
  INTERFACE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
target_link_libraries(benchmarks_interface)

# Benchmark source files
set(SRC_DIR "src")
set(SRC_FILES "")
file(GLOB CURRENT_FILES "${SRC_DIR}/*.cpp" "${SRC_DIR}/*.cxx" "${SRC_DIR}/*.cc"
     "${SRC_DIR}/*.c++")
list(APPEND SRC_FILES ${CURRENT_FILES})

if(NOT SRC_FILES)
  message(WARNING "No C++ source files found in the ${SRC_DIR} directory.")
endif()

set(BENCHMARK_TARGETS "")

# cmake-lint: disable=C0103
foreach(SOURCE_FILE ${SRC_FILES})
  get_filename_component(TARGET_NAME ${SOURCE_FILE} NAME_WE)
  add_executable(${TARGET_NAME} ${SOURCE_FILE})
  set_target_properties(
    ${TARGET_NAME}
    PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/benchmarks"
               RUNTIME_OUTPUT_DIRECTORY_DEBUG "${CMAKE_BINARY_DIR}/benchmarks"
               RUNTIME_OUTPUT_DIRECTORY_RELEASE
               "${CMAKE_BINARY_DIR}/benchmarks")
  target_link_libraries(${TARGET_NAME} PRIVATE benchmarks_interface qpp::qpp
                                               Catch2::Catch2WithMain)
  list(APPEND BENCHMARK_TARGETS ${TARGET_NAME})
endforeach()
