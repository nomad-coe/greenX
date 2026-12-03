# This file is distributed under the terms of the APACHE2 License.
# GreenX Top-level CMakeLists.txt
#
# CMake Variable Descriptions
# PROJECT_BINARY_DIR:  Build directory of the most-recent project() command
# CMAKE_BINARY_DIR: Full path to the top level of the current CMake build tree

cmake_minimum_required(VERSION 3.15.0)

project(greenX
  LANGUAGES Fortran CXX
  VERSION 2.2
  DESCRIPTION "Library for Many-body Green Functions on HPC"
  HOMEPAGE_URL "https://nomad-coe.github.io/greenX/"
)

# Set folder structure for build directory
set(CMAKE_Fortran_BIN_DIRECTORY ${PROJECT_BINARY_DIR}/bin)
set(CMAKE_Fortran_LIB_DIRECTORY ${PROJECT_BINARY_DIR}/lib)
set(CMAKE_Fortran_MODULE_DIRECTORY ${PROJECT_BINARY_DIR}/modules)

# Compile GreenX as an internal library of a parent project (e.g. FHI-aims).
# In this mode GreenX:
#  - does NOT call find_package(BLAS/LAPACK). Instead:
#     * If the parent sets GREENX_LINALG_LIBRARIES before add_subdirectory(),
#       the GreenX libraries are linked against it. It is a list of library
#       names, full paths or targets, in link order.
#     * If the parent does not set it, the BLAS/LAPACK symbols are left
#       unresolved, and the parent resolves them when it links its final
#       executable.
#     * Leaving it unset is fine for static GreenX libraries. Shared ones
#       need GREENX_LINALG_LIBRARIES so that they record which BLAS/LAPACK
#       they depend on.
#  - does not build its test/utility executables (they would need BLAS/LAPACK).
#  - does not modify the parent's install prefix, build type or compiler flags.
#  - does not export the greenXTargets CMake package.

option(ENABLE_GREENX_INTERNAL "Enable GreenX compilation as internal library" OFF)

if(${ENABLE_GREENX_INTERNAL})
  # Targets are installed by the parent project (no greenXTargets export)
  set(GX_INSTALL_EXPORT "")
else()
  set(GX_INSTALL_EXPORT EXPORT greenXTargets)
  # Set installation location
  if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    set(default_install_prefix "${PROJECT_SOURCE_DIR}/install")
    set(CMAKE_INSTALL_PREFIX ${default_install_prefix}
      CACHE STRING "Choose the installation directory. Default location is ${default_install_prefix}"
      FORCE)
  endif()
endif()

# Define GNU standard installation directories
include(GNUInstallDirs)

# the set the include directory where the mod files will be installed. the include directory is compiler dependent.
if(NOT DEFINED CMAKE_INSTALL_Fortran_MODULES)
  set(CMAKE_INSTALL_Fortran_MODULES
      "${CMAKE_INSTALL_FULL_INCLUDEDIR}/${PROJECT_NAME}/${CMAKE_Fortran_COMPILER_ID}-${CMAKE_Fortran_COMPILER_VERSION}"
  )
endif()

# CMake module directory
set(CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake" ${CMAKE_MODULE_PATH})

if(NOT ${ENABLE_GREENX_INTERNAL})
  # Defines build type
  include(cmake/StandardProjectSettings.cmake)

  # Compiler flags
  include(cmake/CompilerFlags.cmake)

  # Compiler warnings
  include(cmake/CompilerWarnings.cmake)
endif()

# Allows CMake to compile external projects and submodules.
include(ExternalProject)

# External libraries
if(${ENABLE_GREENX_INTERNAL})
  # BLAS/LAPACK come from the parent project. A normal variable, not a cache
  # entry, so that only a parent setting it has any effect.
  if(GREENX_LINALG_LIBRARIES)
    message(STATUS "GreenX internal library: linking BLAS/LAPACK from "
                   "GREENX_LINALG_LIBRARIES: ${GREENX_LINALG_LIBRARIES}")
  else()
    message(STATUS "GreenX internal library: BLAS/LAPACK left to the parent's "
                   "final link")
  endif()
  set(BLAS_LIBRARIES "")
  set(LAPACK_LIBRARIES "${GREENX_LINALG_LIBRARIES}")
else()
  # Note, for Blas and Lapack, this is also able to find vendor-specific versions:
  # https://cmake.org/cmake/help/v3.15/module/FindBLAS.html
  find_package(BLAS REQUIRED)
  find_package(LAPACK REQUIRED)
endif()

option(ENABLE_GREENX_CTEST "Enable GreenX CTest" ON)
if (${ENABLE_GREENX_CTEST})
   # Python required for application testing
   include(cmake/python3.cmake)
   find_package(Python3 3.7 COMPONENTS Interpreter Development)
   if (Python3_FOUND)
      message("-- Python 3 interpreter version: " ${Python3_VERSION})
   else()
      message("-- Python 3 interpreter not found")
   endif()

   # Enable ctest
   enable_testing()

   # Application test python module
   # Note, pygreenx dependencies should be handled pygreenx
   # pygreenx version specified in its setup.cfg
   find_python_module(pygreenx VERSION 0.0.1)
   if (NOT pygreenx_FOUND)
      message("-- pygreenx is required for application testing. To install it, cd <PROJECTROOT>/python and run `pip install -e .`")
   endif ()
endif()   

# Optional unit testing lib
option(ENABLE_GREENX_UNIT_TESTS "Enable GreenX Unit Testing" OFF)

# Our library directories
option(BUILD_SHARED_LIBS "Build using shared libraries" ON)
add_subdirectory(GX-common)
option(AC_COMPONENT "Enable the Analytical Continuation component" ON)
if (${AC_COMPONENT})
   # Optional multiple precision arithmetic
   option(ENABLE_GNU_GMP "Enable the GNU GMP library for multiple precision arithmetic" ON)
   if (${ENABLE_GNU_GMP})
      # Set C++ 17 standard for GMP
      set(CMAKE_CXX_STANDARD 17)
      # Find GMP
      find_package(GMPXX)
   endif()
   add_subdirectory(GX-AnalyticContinuation)
endif()
option(MINIMAX_COMPONENT "Enable the minimax time-frequency grids component" ON)
if (${MINIMAX_COMPONENT})
   add_subdirectory(GX-TimeFrequency)
endif ()

option (LBASIS_COMPONENT "Enable the localized basis component" OFF) 
if (${LBASIS_COMPONENT})
   add_subdirectory(GX-LocalizedBasis)
endif()

# Elements to compile the libraries inside submodules
option(COMPILE_SUBMODULES "Compile GreenX component contained inside submodules" OFF)
if (${COMPILE_SUBMODULES})
  # zofu is needed for IDieL regression tests
  if (${ENABLE_GREENX_UNIT_TESTS})
    # Function for generating unit test executables (assumes Zofu)
    include(cmake/unit_test_functions.cmake)
    # find ZOFU in $ZOFU_PATH or build on the fly
    include(cmake/Findzofu.cmake)
  endif()
  # Build IDieL
  set(IDieL_SOURCE "${PROJECT_SOURCE_DIR}/GX-q=0/IDieL/")
  set(IDieL_CMAKE_OPTIONS "" CACHE STRING "Other IDieL options to build IDieL")
  # Check if IDieL source directory exists
  if (EXISTS ${IDieL_SOURCE})
    ExternalProject_Add(IDieL
        SOURCE_DIR ${IDieL_SOURCE}
        PREFIX ${IDieL_SOURCE}
        CMAKE_ARGS -DCMAKE_INSTALL_PREFIX=<INSTALL_DIR>
                   -DCMAKE_Fortran_COMPILER=gfortran
                   ${IDieL_CMAKE_OPTIONS}
        BUILD_COMMAND make -j4
        INSTALL_COMMAND make install
        TEST_COMMAND cd ${IDieL_SOURCE}/src/IDieL-build/test && ctest --output-on-failure -C $<CONFIGURATION>
    )
  # Now properly link our IDieL installation from the IDieL install directory to the common one from GreenX
  set(IDieL_INSTALL_DIR "${IDieL_SOURCE}/IDieL")
  install(FILES ${IDieL_INSTALL_DIR}/lib/libIDieL.so DESTINATION ${CMAKE_INSTALL_PREFIX}/lib)
  install(DIRECTORY ${IDieL_INSTALL_DIR}/include/
        DESTINATION ${CMAKE_INSTALL_Fortran_MODULES}
        FILES_MATCHING PATTERN "*d")
  else()
    message(FATAL_ERROR "IDieL source directory not found: ${IDieL_SOURCE}. You can obtain it by executing 'git submodule update --init'.")
  endif()

endif()

# Install libpaw
option(PAW_COMPONENT "Enable the PAW component" OFF)
if (${PAW_COMPONENT})
   set(LIBPAW_SOURCE "${PROJECT_SOURCE_DIR}/GX-PAW/")
   ExternalProject_Add(LIBPAW
      SOURCE_DIR ${LIBPAW_SOURCE}
      PREFIX ${LIBPAW_SOURCE}
      CMAKE_ARGS -DCMAKE_INSTALL_PREFIX=<INSTALL_DIR>
                 -DCMAKE_Fortran_COMPILER=gfortran
      BUILD_COMMAND make -j 1
      INSTALL_COMMAND make install)
   # Now properly link our LIBPAW installation from the LIBPAW install directory to the common one from GreenX
   set(LIBPAW_INSTALL_DIR "${LIBPAW_SOURCE}/libpaw-greenx")
   install(FILES ${LIBPAW_INSTALL_DIR}/lib/libabinit_common.a DESTINATION ${CMAKE_INSTALL_PREFIX}/lib)
   install(FILES ${LIBPAW_INSTALL_DIR}/lib/libpaw.so DESTINATION ${CMAKE_INSTALL_PREFIX}/lib)
   install(DIRECTORY ${LIBPAW_INSTALL_DIR}/include/
           DESTINATION ${CMAKE_INSTALL_Fortran_MODULES}
           FILES_MATCHING PATTERN "*d")
endif()

# Documentation
option(ENABLE_GREENX_DOCS "Enable documentation" OFF)
if (${ENABLE_GREENX_DOCS})
  find_program(DOXYGEN doxygen REQUIRED)
  message("-- Doxygen documentation support enabled.")
  set(doxy_output "documentation")
  file(MAKE_DIRECTORY ${doxy_output})
  add_custom_target(docs COMMAND ${DOXYGEN} ${PROJECT_SOURCE_DIR}/Doxyfile)
endif ()

# The CMake package (greenXConfig.cmake) is only exported for standalone builds
if(${ENABLE_GREENX_INTERNAL})
  return()
endif()

install(
    EXPORT      greenXTargets
    NAMESPACE   greenX::
    FILE        greenXTargets.cmake
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/greenX"
)

configure_file("${PROJECT_SOURCE_DIR}/cmake/greenXConfig.cmake.in"
               "${PROJECT_BINARY_DIR}/greenXConfig.cmake" @ONLY)

install(
    FILES "${PROJECT_BINARY_DIR}/greenXConfig.cmake"
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/greenX"
)

install(
  FILES "${PROJECT_SOURCE_DIR}/cmake/Findzofu.cmake"
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/greenX"
)
install(
  FILES "${PROJECT_SOURCE_DIR}/cmake/FindGMPXX.cmake"
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/greenX"
)
