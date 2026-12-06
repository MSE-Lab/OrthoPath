cmake_minimum_required(VERSION 3.20)

project(OrthoPath
        VERSION 0.1.0
        DESCRIPTION "Ortholog Identification via Iterative Penalty Path Search"
        LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Find OpenMP
find_package(OpenMP REQUIRED)
message(STATUS "OpenMP compiler flags: ${OpenMP_CXX_FLAGS}")

set(KMER_TOOL_SOURCES
    src/main.cpp
    src/sketch.cpp
    src/classify.cpp
    src/download.cpp
    src/kmer_extractor.cpp
    src/kmer_positions.cpp
    src/minhash.cpp
    src/sketch_database.cpp
    src/idf_calculator.cpp
    src/binary_io.cpp
    src/kmer_sketch_utils.cpp
    src/MurmurHash3.cpp
    src/protein_cluster.cpp
    src/ipps_engine.cpp
    src/simple_mcl.cpp
    src/smith_waterman.cpp
)

add_library(omegamash_lib ${KMER_TOOL_SOURCES})
add_library(omegamash::lib ALIAS omegamash_lib)

target_include_directories(omegamash_lib
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)

# Link OpenMP to the library so all source files can use it
target_link_libraries(omegamash_lib PUBLIC OpenMP::OpenMP_CXX)

if (MSVC)
    target_compile_options(omegamash_lib
        PRIVATE
            /permissive-
            /Zc:preprocessor
    )
else ()
    target_compile_options(omegamash_lib 
        PRIVATE
            -Wall
            -Wextra
            -Wpedantic
            -Wno-implicit-fallthrough   # MurmurHash3 的 switch fall-through 是有意的
    )
endif ()

add_executable(omegamash src/main.cpp)
target_link_libraries(omegamash PRIVATE omegamash::lib)
add_executable(protein-cluster tools/protein_cluster_cli.cpp)
target_link_libraries(protein-cluster PRIVATE omegamash::lib)
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9.0)
    target_link_libraries(omegamash_lib PUBLIC stdc++fs)
    target_link_libraries(omegamash PRIVATE stdc++fs)
endif ()

