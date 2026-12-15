cmake_minimum_required(VERSION 3.14)

option(EXADIS_PYTHON_BINDING "Build ExaDiS python module" ON)
option(EXADIS_FFT "Build ExaDiS ForceFFT module" ON)
option(EXADIS_FULL_UNIFIED_MEMORY "Maximal use of unified memory" ON)
option(EXADIS_USE_COMPUTE_MAPS "Use compute maps instead of atomics" OFF)

option(EXADIS_BUILD_EXAMPLES "Build ExaDiS examples" OFF)
option(EXADIS_BUILD_TESTS "Build ExaDiS tests" OFF)
option(EXADIS_BUILD_RUNS "Build ExaDiS run cases" OFF)
option(EXADIS_BUILD_TOOLS "Build ExaDiS tools" OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

#set(CMAKE_CXX_FLAGS "-Wall -Wextra")
set(CMAKE_CXX_FLAGS_DEBUG "-g")
set(CMAKE_CXX_FLAGS_RELEASE "-O3")

option(Kokkos_ENABLE_SERIAL "Kokkos enable SERIAL" On)
option(Kokkos_ENABLE_OPENMP "Kokkos enable OPENMP" On)
option(Kokkos_ENABLE_CUDA "Kokkos enable CUDA" Off)
option(Kokkos_ENABLE_CUDA_LAMBDA "Kokkos enable CUDA LAMBDA" Off)
option(Kokkos_ENABLE_HIP "Kokkos enable HIP" Off)
option(Kokkos_ENABLE_SYCL "Kokkos enable SYCL" Off)

if(NOT PROJECT_SOURCE_DIR)
    message(STATUS "ExaDiS standalone build")
    if(DEFINED SYS)
        if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/cmake/sys.cmake.${SYS}")
            message(STATUS "ExaDiS options set by cmake/sys.cmake.${SYS}")
            include(cmake/sys.cmake.${SYS})
        else()
            message(FATAL_ERROR "cmake/sys.cmake.${SYS} does not exist")
        endif()
    endif()
    if(Kokkos_ENABLE_CUDA)
        set(CMAKE_CXX_COMPILER ${CMAKE_CURRENT_SOURCE_DIR}/kokkos/bin/nvcc_wrapper)
    endif()
else()
    message(STATUS "ExaDiS embedded build")
    message(STATUS "CMAKE_PROJECT_NAME: ${CMAKE_PROJECT_NAME}")
endif()

set(EXADIS_MACROS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/cmake/macros")

project(ExaDiS
    VERSION 0.3.0
    LANGUAGES CXX
)

set(CMAKE_POSITION_INDEPENDENT_CODE ON)

#---------------------------------------------------------
# KOKKOS package
#---------------------------------------------------------
# Kokkos requires C++17. Make sure it is properly set in case some
# third-party subprojects wrote a different version into the cache.
if(DEFINED CMAKE_CXX_STANDARD AND CMAKE_CXX_STANDARD LESS 17)
    message(STATUS "Raising CMAKE_CXX_STANDARD from ${CMAKE_CXX_STANDARD} to 17 (required by Kokkos)")
    set(CMAKE_CXX_STANDARD 17 CACHE STRING "C++ standard" FORCE)
    set(CMAKE_CXX_STANDARD 17)
endif()
find_package(Kokkos QUIET)
if(NOT Kokkos_FOUND)
    get_filename_component(kokkos_path "kokkos/core" REALPATH)
    if(EXISTS "${kokkos_path}")
        add_subdirectory(kokkos)
    else()
        message(FATAL_ERROR 
            "ExaDiS requires the kokkos package\n"
            "Initialize the submodules with:\n"
            "  git submodule init\n"
            "  git submodule update\n"
            "OR\n"
            "Provide the path to your local kokkos installation with option -DKokkos_ROOT=...\n"
        )
    endif()
endif()

#---------------------------------------------------------
# FFT libraries
#---------------------------------------------------------
if(EXADIS_FFT)
    if(Kokkos_ENABLE_CUDA)
        message(STATUS "Requiring cuFFT")
        set(FFT_LIB cufft)
    elseif(Kokkos_ENABLE_HIP)
        message(STATUS "Requiring hipFFT")
        set(FFT_LIB hipfft)
    elseif(Kokkos_ENABLE_SYCL)
        message(STATUS "Requiring MKL FFT")
        find_package(MKL CONFIG REQUIRED PATHS $ENV{MKLROOT})
        set(FFT_LIB MKL::MKL_SYCL::DFT)
    else()
        message(STATUS "Requiring FFTW")
        set(FFT_INC_DIR ${FFTW_INC_DIR})
        find_library(FFT_LIB fftw3 HINTS ${FFTW_LIB_DIR} REQUIRED)
        add_definitions(-DFFTW)
    endif()
    add_definitions(-DEXADIS_FFT)
endif()

#---------------------------------------------------------
# ExaDiS
#---------------------------------------------------------
set(EXADIS_SUBDIRECTORIES
    ${CMAKE_CURRENT_SOURCE_DIR}/src/force_types
    ${CMAKE_CURRENT_SOURCE_DIR}/src/mobility_types
    ${CMAKE_CURRENT_SOURCE_DIR}/src/neighbor_types
    ${CMAKE_CURRENT_SOURCE_DIR}/src/collision_types
    ${CMAKE_CURRENT_SOURCE_DIR}/src/integrator_types
    ${CMAKE_CURRENT_SOURCE_DIR}/src/topology_types
    ${CMAKE_CURRENT_SOURCE_DIR}/src/cross_slip_types
)

# Packages compiled into ExaDiS (EXADIS_PACKAGES option)
include("${EXADIS_MACROS_DIR}/packages.cmake")

set(EXADIS_INCLUDE_DIRS
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_BINARY_DIR}/src/force_types
    ${CMAKE_CURRENT_BINARY_DIR}/src/mobility_types
    ${EXADIS_SUBDIRECTORIES}
    ${EXADIS_PACKAGE_DIRS}
    ${FFT_INC_DIR}
)

set(EXADIS_EXTERN_LIBS
    Kokkos::kokkos
    ${FFT_LIB}
    ${EXADIS_LINK_OPTIONS}
)

add_definitions(-DEXADIS_ROOT_DIR=${CMAKE_CURRENT_SOURCE_DIR})
if(NOT EXADIS_FULL_UNIFIED_MEMORY)
    add_definitions(-DEXADIS_FULL_UNIFIED_MEMORY=0)
endif()
if(EXADIS_USE_COMPUTE_MAPS)
    add_definitions(-DEXADIS_USE_COMPUTE_MAPS)
endif()

add_subdirectory(src)

if(EXADIS_PYTHON_BINDING)
    add_subdirectory(python)
endif()

# Package build scripts (CMakeLists.txt of the enabled packages), processed
# once the exadis and pyexadis targets exist so that packages can build their
# own targets and add sources to pyexadis (e.g. target_sources(pyexadis ...))
foreach(PKG_DIR ${EXADIS_PACKAGE_DIRS})
    if(EXISTS "${PKG_DIR}/CMakeLists.txt")
        get_filename_component(PKG_NAME "${PKG_DIR}" NAME)
        add_subdirectory("${PKG_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/packages/${PKG_NAME}")
    endif()
endforeach()
if(EXADIS_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()
if(EXADIS_BUILD_TESTS)
    add_subdirectory(tests)
endif()
if(EXADIS_BUILD_RUNS)
    add_subdirectory(runs)
endif()
if(EXADIS_BUILD_TOOLS)
    add_subdirectory(tools)
endif()
