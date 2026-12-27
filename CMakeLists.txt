cmake_minimum_required(VERSION 3.12)
project("SCITOOLS" LANGUAGES C Fortran)


# make sure that the default is a RELEASE
if (NOT CMAKE_BUILD_TYPE)
  set (CMAKE_BUILD_TYPE RELEASE CACHE STRING
      "Choose the type of build, options are: None Debug Release."
      FORCE)
endif (NOT CMAKE_BUILD_TYPE)

# FFLAGS depend on the compiler
get_filename_component (Fortran_COMPILER_NAME ${CMAKE_Fortran_COMPILER} NAME)


set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/include)

set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)

# ~~ Commenly shared libs ~~
set(COMMON_LIBS "")

# Require MPI for this project:
if(mpi)
   message(STATUS "Building with MPI")
   find_package(MPI REQUIRED COMPONENTS Fortran)
   list(APPEND COMMON_LIBS MPI::MPI_Fortran)
   set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -DMPI")
endif(mpi)

# ~~ Add HDF5 ~~
# Set HDF5_ROOT to the HDF5 installation prefix if it is in a non-standard location,
# e.g.: -DHDF5_ROOT=/opt/homebrew/opt/hdf5
if (hdf5)
  message(STATUS "Building with HDF5")
  find_package(HDF5 REQUIRED COMPONENTS Fortran)
  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -DWITHHDF5")
  include_directories(${HDF5_INCLUDE_DIRS})
  list(APPEND COMMON_LIBS ${HDF5_Fortran_LIBRARIES} ${HDF5_LIBRARIES})
endif (hdf5)

# ~~ Add BLAS/LAPACK ~~
# Controlled via BLA_VENDOR, e.g.: -DBLA_VENDOR=OpenBLAS
# Common values: OpenBLAS, Intel10_64lp, Intel10_64lp_seq, Accelerate, Generic, FLAME, etc.
# See CMake's FindBLAS/FindLAPACK documentation for the full list.
find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)
list(APPEND COMMON_LIBS ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
message(STATUS "BLAS:   ${BLAS_LIBRARIES}")
message(STATUS "LAPACK: ${LAPACK_LIBRARIES}")

# ~~ Add modern quadrature ~~
if (modernquad)
  message(STATUS "Building with modern quadrature")
  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -DMODERNQUAD")
endif (modernquad)

# ~~ CMake Configuration ~~
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ~~ Libraries ~~
link_directories(${CMAKE_LIBRARY_PATH})

# ~~ Paths and Subdirs ~~
include_directories(${CMAKE_INCLUDE_PATH})

add_subdirectory(src)


# ~~ Include Guard ~~
set(CONFIGURED_ONCE TRUE CACHE INTERNAL
    "A flag showing, that CMake has configured at least once.")
