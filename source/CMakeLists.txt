cmake_minimum_required(VERSION 3.18)

project(QudaLaph
    VERSION 1.0
    DESCRIPTION "Lattice QCD applications using QUDA and the stochastic Laph method"
    LANGUAGES CXX C)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(GNUInstallDirs)
set(CMAKE_SKIP_BUILD_RPATH FALSE)
set(CMAKE_BUILD_WITH_INSTALL_RPATH TRUE)
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

# 1. Parallel vs Serial Setup
set(ARCH "INVALID" CACHE STRING "Must set either -DARCH=PARALLEL or -DARCH=SERIAL")
if(ARCH STREQUAL "PARALLEL")
    message(STATUS "Parallel build enabled (MPI + Multi-GPU)")
    add_compile_definitions(ARCH_PARALLEL MPI_COMMS MULTI_GPU)
    find_package(MPI REQUIRED)
elseif(ARCH STREQUAL "SERIAL")
    message(STATUS "Serial build enabled")
    add_compile_definitions(ARCH_SERIAL)
else()
    message(FATAL_ERROR "Must define ARCH to be PARALLEL or SERIAL")
endif()

# 2. Host CBLAS Setup
set(HOSTCBLAS "INVALID" CACHE STRING "Must define HOSTCBLAS")
if(HOSTCBLAS STREQUAL "GSLCBLAS")
    message(STATUS "Using GSL CBLAS on host")
    add_compile_definitions(USE_GSL_CBLAS)
elseif(HOSTCBLAS STREQUAL "OPENBLAS")
    message(STATUS "Using OpenBLAS on host")
    add_compile_definitions(USE_OPENBLAS)
else()
    message(FATAL_ERROR "Must define HOSTCBLAS to be GSLCBLAS or OPENBLAS")
endif()

if(NOT CBLAS_LIB OR NOT CBLAS_INC)
    message(FATAL_ERROR "Please provide -DCBLAS_LIB and -DCBLAS_INC")
endif()

add_library(cblas SHARED IMPORTED)
set_target_properties(cblas PROPERTIES
    IMPORTED_LOCATION "${CBLAS_LIB}"
    INTERFACE_INCLUDE_DIRECTORIES "${CBLAS_INC}"
)

# 3. QUDA Direct Import
if(NOT QUDA_DIR)
    message(FATAL_ERROR "QUDA_DIR must be set")
endif()

set(QUDA_INCDIR "${QUDA_DIR}/include")
find_library(QUDA_LIB quda PATHS "${QUDA_DIR}/lib" "${QUDA_DIR}/lib64" NO_DEFAULT_PATH)

if(NOT QUDA_LIB)
    message(FATAL_ERROR "Could not find libquda.so in ${QUDA_DIR}/lib")
endif()

add_library(quda SHARED IMPORTED)
set_target_properties(quda PROPERTIES
    IMPORTED_LOCATION "${QUDA_LIB}"
    INTERFACE_INCLUDE_DIRECTORIES "${QUDA_INCDIR}"
)

# 4. CUDA Toolkit & Driver / NVML Stubs
if(NOT GPUTOOLKIT_DIR)
    if(DEFINED ENV{CUDA_HOME})
        set(GPUTOOLKIT_DIR $ENV{CUDA_HOME})
    else()
        set(GPUTOOLKIT_DIR "/opt/apps/cuda/13.0.2")
    endif()
endif()

set(GPUTOOLKIT_INCDIR "${GPUTOOLKIT_DIR}/include")
set(GPUTOOLKIT_LIBDIR "${GPUTOOLKIT_DIR}/lib64")
set(GPUTOOLKIT_STUBS  "${GPUTOOLKIT_DIR}/lib64/stubs")

find_package(CUDAToolkit REQUIRED)

find_library(CUDA_STUB_LIB cuda PATHS "${GPUTOOLKIT_STUBS}" NO_DEFAULT_PATH)
find_library(NVML_STUB_LIB nvidia-ml PATHS "${GPUTOOLKIT_STUBS}" NO_DEFAULT_PATH)

# 5. OpenMP and HDF5
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    message(STATUS "OpenMP enabled")
    add_compile_definitions(OPENMP)
endif()

find_package(HDF5 COMPONENTS C)

# 6. Target Executable
add_executable(quda_laph)

target_sources(quda_laph PRIVATE
    quda_laph.cc
    byte_handler.cc
    dilution_handler.cc
    dilution_scheme_info.cc
    field_ops.cc
    field_smearing_info.cc
    filelist_info.cc
    gauge_configuration_handler.cc
    gauge_configuration_info.cc
    gluon_smearing_handler.cc
    inverter_info.cc
    io_fm_handler.cc
    laph_eigen_info.cc
    laph_noise.cc
    laph_noise_info.cc
    laph_stdio.cc
    latt_field.cc
    layout_info.cc
    momenta.cc
    nrqcd_evolver.cc
    perambulator_handler.cc
    quark_action_info.cc
    quark_smearing_handler.cc
    quda_info.cc
    read_gauge_field.cc
    stop_watch.cc
    task_quark_perambulators.cc
    task_smear_gauge_field.cc
    task_smear_quark_field.cc
    utils.cc
    verbosity_info.cc
    xml_handler.cc
)

target_compile_options(quda_laph PRIVATE -include "${CMAKE_CURRENT_SOURCE_DIR}/quda_compat.h")

target_include_directories(quda_laph PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/../include
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${GPUTOOLKIT_INCDIR}
    ${QUDA_INCDIR}
)

if(HDF5_FOUND)
    target_include_directories(quda_laph PRIVATE ${HDF5_INCLUDE_DIRS})
endif()

target_link_directories(quda_laph PRIVATE
    ${GPUTOOLKIT_LIBDIR}
    ${GPUTOOLKIT_STUBS}
)

target_link_options(quda_laph PRIVATE
    "-Wl,-rpath-link,${GPUTOOLKIT_STUBS}"
    "-Wl,-rpath,${QUDA_DIR}/lib:${GPUTOOLKIT_LIBDIR}"
)

target_link_libraries(quda_laph PRIVATE
    quda
    cblas
    CUDA::cudart
    ${CUDA_STUB_LIB}
    ${NVML_STUB_LIB}
)

if(TARGET MPI::MPI_CXX)
    target_link_libraries(quda_laph PRIVATE MPI::MPI_CXX MPI::MPI_C)
endif()

if(TARGET OpenMP::OpenMP_CXX)
    target_link_libraries(quda_laph PRIVATE OpenMP::OpenMP_CXX)
endif()

if(HDF5_FOUND)
    target_link_libraries(quda_laph PRIVATE ${HDF5_LIBRARIES})
endif()

install(TARGETS quda_laph DESTINATION ${CMAKE_INSTALL_BINDIR})
