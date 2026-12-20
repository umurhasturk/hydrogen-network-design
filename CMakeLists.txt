cmake_minimum_required(VERSION 3.20)
project(hydrogen_network_design VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ------------------------------------------------------------------------------
# Build options
# ------------------------------------------------------------------------------
option(HND_ENABLE_OPENMP "Enable OpenMP parallelism when available" ON)
option(HND_BUILD_TESTS   "Build CTest smoke tests" ON)

# Helper to apply strict warnings to project targets (not third-party headers).
function(hnd_set_warnings target_name)
    if(MSVC)
        target_compile_options(${target_name} PRIVATE /W4 /permissive-)
    else()
        target_compile_options(${target_name} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
endfunction()

# ------------------------------------------------------------------------------
# Gurobi discovery (required)
# ------------------------------------------------------------------------------
if(DEFINED ENV{GUROBI_HOME} AND NOT DEFINED GUROBI_HOME)
    set(GUROBI_HOME "$ENV{GUROBI_HOME}")
endif()

find_path(GUROBI_INCLUDE_DIR
    NAMES gurobi_c++.h
    HINTS
        ${GUROBI_HOME}/include
        $ENV{GUROBI_HOME}/include
)

find_library(GUROBI_CXX_LIBRARY
    NAMES gurobi_c++ gurobi_g++8.5 gurobi_g++11.3
    HINTS
        ${GUROBI_HOME}/lib
        $ENV{GUROBI_HOME}/lib
)

find_library(GUROBI_C_LIBRARY
    NAMES gurobi120 gurobi110 gurobi100 gurobi95
    HINTS
        ${GUROBI_HOME}/lib
        $ENV{GUROBI_HOME}/lib
)

if(NOT GUROBI_INCLUDE_DIR OR NOT GUROBI_CXX_LIBRARY OR NOT GUROBI_C_LIBRARY)
    message(FATAL_ERROR
        "Gurobi was not found. "
        "Set GUROBI_HOME (or pass -DGUROBI_HOME=/path/to/gurobi)."
    )
endif()

message(STATUS "Gurobi include: ${GUROBI_INCLUDE_DIR}")
message(STATUS "Gurobi C++ lib: ${GUROBI_CXX_LIBRARY}")
message(STATUS "Gurobi C lib:   ${GUROBI_C_LIBRARY}")

# Optional OpenMP support (Apple Clang builds cleanly without libomp).
set(HND_OPENMP_TARGET "")
if(HND_ENABLE_OPENMP)
    find_package(OpenMP QUIET)
    if(OpenMP_CXX_FOUND)
        message(STATUS "OpenMP found: enabling parallel loops")
        set(HND_OPENMP_TARGET OpenMP::OpenMP_CXX)
    else()
        message(STATUS "OpenMP not found: building single-threaded")
    endif()
endif()

# ------------------------------------------------------------------------------
# Core library (instance generator, costs, scenarios, PH math, utilities)
# ------------------------------------------------------------------------------
add_library(hnd_core STATIC
    src/core/num.cpp
    src/core/graph.cpp
    src/core/costs.cpp
    src/core/param.cpp
    src/core/ph_data.cpp
    src/core/utils.cpp
)
target_include_directories(hnd_core
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)
if(HND_OPENMP_TARGET)
    target_link_libraries(hnd_core PUBLIC ${HND_OPENMP_TARGET})
endif()
hnd_set_warnings(hnd_core)

# ------------------------------------------------------------------------------
# Gurobi-backed solvers: Extensive Form, Mean Model, PH, Benders
# ------------------------------------------------------------------------------
add_library(hnd_gurobi STATIC
    src/solvers/problem_generator.cpp
    src/solvers/extensive_form.cpp
    src/solvers/ph_subproblem.cpp
    src/solvers/progressive_hedging.cpp
    src/solvers/benders.cpp
)
target_include_directories(hnd_gurobi
    SYSTEM PUBLIC ${GUROBI_INCLUDE_DIR}
    PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_link_libraries(hnd_gurobi
    PUBLIC
        hnd_core
        ${GUROBI_CXX_LIBRARY}
        ${GUROBI_C_LIBRARY}
)
if(UNIX AND NOT APPLE)
    target_link_libraries(hnd_gurobi PUBLIC pthread dl)
endif()
hnd_set_warnings(hnd_gurobi)

# ------------------------------------------------------------------------------
# Main CLI executable
# ------------------------------------------------------------------------------
add_executable(hnd src/main.cpp)
target_link_libraries(hnd PRIVATE hnd_gurobi)
hnd_set_warnings(hnd)

# ------------------------------------------------------------------------------
# Smoke tests
# ------------------------------------------------------------------------------
if(HND_BUILD_TESTS)
    enable_testing()
    add_executable(hnd_smoke_tests tests/smoke_tests.cpp)
    target_link_libraries(hnd_smoke_tests PRIVATE hnd_core)
    hnd_set_warnings(hnd_smoke_tests)
    add_test(NAME smoke_tests COMMAND hnd_smoke_tests)
endif()
