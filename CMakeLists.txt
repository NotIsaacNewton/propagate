cmake_minimum_required(VERSION 3.29)
project(propagate)

set(CMAKE_CXX_STANDARD 23)

# flag to build for intel chips
option(BUILD_INTEL "Build for x86_64 using real FFTW3" OFF)
# flag to build for picky HPCs
option(BUILD_HPC "Build for HPC with static linking" OFF)

# configure OpenMP
if(NOT BUILD_INTEL AND NOT BUILD_HPC)
    set(OpenMP_ROOT "/opt/homebrew/opt/libomp")
endif()
find_package(OpenMP REQUIRED)

# configure LAPACK and LAPACKE
if(BUILD_HPC)
    find_path(MKL_INCLUDE_DIR
            NAMES mkl_lapacke.h
            PATHS $ENV{MKLROOT}/include
            REQUIRED
    )
    find_path(CBLAS_INCLUDE_DIR
            NAMES mkl_cblas.h
            PATHS $ENV{MKLROOT}/include
            REQUIRED
    )
    find_library(MKL_LIBRARY
            NAMES mkl_rt
            PATHS $ENV{MKLROOT}/lib/intel64
            REQUIRED
    )
    set(LAPACK_INCLUDE_DIR ${MKL_INCLUDE_DIR})
    set(LAPACK_LIBRARIES ${MKL_LIBRARY})
    set(LAPACK_DEFINITIONS USE_MKL lapack_complex_double=std::complex<double>)
elseif(BUILD_INTEL)
    find_package(LAPACK REQUIRED)
    find_path(LAPACKE_INCLUDE_DIR
            NAMES lapacke.h
            REQUIRED
    )
    find_library(LAPACKE_LIBRARY
            NAMES lapacke
            REQUIRED
    )
    set(LAPACK_INCLUDE_DIR ${LAPACKE_INCLUDE_DIR})
    set(LAPACK_LIBRARIES ${LAPACKE_LIBRARY} ${LAPACK_LIBRARIES})
endif()

# configure fftw3
if(BUILD_HPC)
    set(FFTW3_DIR $ENV{HOME}/fftw)
    set(CMAKE_EXE_LINKER_FLAGS "-static-libstdc++ -static-libgcc")
    include_directories(${FFTW3_DIR}/include)
    link_directories(${FFTW3_DIR}/lib)
    set(FFT_LIBS fftw3_omp fftw3 m)
elseif(BUILD_INTEL)
    set(FFT_LIBS fftw3 m)
else()
    set(ARMPL_DIR /opt/arm/armpl_25.04_flang-new_clang_19)
    include_directories(${ARMPL_DIR}/include)
    link_directories(${ARMPL_DIR}/lib)
    set(FFT_LIBS armpl)
endif()

# find, add, and target library of shared tools
file(GLOB_RECURSE lib CONFIGURE_DEPENDS
        "${CMAKE_CURRENT_SOURCE_DIR}/lib/*.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/lib/potentials/*.cpp")
add_library(LIB STATIC ${lib})
target_include_directories(LIB PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/lib
        ${CMAKE_CURRENT_SOURCE_DIR}/lib/potentials
        ${OpenMP_ROOT}/include ${LAPACK_INCLUDE_DIR}
        ${CBLAS_INCLUDE_DIR})
target_link_libraries(LIB PUBLIC OpenMP::OpenMP_CXX ${LAPACK_LIBRARIES})

# find directories with main programs and source codes
set(apps ${CMAKE_CURRENT_SOURCE_DIR}/apps)
set(propagate ${apps}/propagate)
set(potential ${apps}/potentials)
set(wavepacket ${apps}/wavepackets)
file(GLOB_RECURSE PROPAGATE CONFIGURE_DEPENDS "${propagate}/*.cpp")
file(GLOB_RECURSE POTENTIAL CONFIGURE_DEPENDS "${potential}/*.cpp")
file(GLOB_RECURSE WAVEPACKET CONFIGURE_DEPENDS "${wavepacket}/*.cpp")

# compile with optimizations + extra HPC definitions
if(BUILD_HPC)
    set(ARCH_FLAGS -mavx2)
elseif(BUILD_INTEL)
    set(ARCH_FLAGS -march=native)
else()
    set(ARCH_FLAGS -march=native)
endif()
target_compile_options(LIB PUBLIC -O3 ${ARCH_FLAGS})
if(LAPACK_DEFINITIONS)
    target_compile_definitions(LIB PUBLIC ${LAPACK_DEFINITIONS})
endif()

# build propagate
add_executable(propagate ${PROPAGATE})
target_link_libraries(propagate LIB ${FFT_LIBS} OpenMP::OpenMP_CXX)

# build wavepacket
add_executable(wavepacket ${WAVEPACKET})
target_link_libraries(wavepacket LIB ${FFT_LIBS} OpenMP::OpenMP_CXX)

# build potential
add_executable(potential ${POTENTIAL})
target_link_libraries(potential LIB ${FFT_LIBS} OpenMP::OpenMP_CXX)
