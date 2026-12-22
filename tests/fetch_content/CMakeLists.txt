cmake_minimum_required(VERSION 3.25)
project(consumer LANGUAGES CXX)

set(BUILD_SHARED_LIBS ON)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

include(FetchContent)
FetchContent_Declare(tetramesh SOURCE_DIR ${TETRAMESH_DIR})
FetchContent_MakeAvailable(tetramesh)

foreach(name tetramesh_tests tetramesh_bench_refine tetramesh_example_cube)
    if(TARGET ${name})
        message(FATAL_ERROR "${name} must not be built for users of tetramesh")
    endif()
endforeach()

add_library(mesher mesher.cpp)
set_target_properties(mesher PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
target_link_libraries(mesher PRIVATE tetramesh::tetramesh)

add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE mesher)
