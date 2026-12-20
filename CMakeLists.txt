cmake_minimum_required(VERSION 3.22)
project(BLAMM VERSION 2.0.0 DESCRIPTION "BLAS Accelerated Motif Matching" LANGUAGES C CXX)

include(GNUInstallDirs)
include(CTest)

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
endif()

find_package(Threads REQUIRED)
find_package(ZLIB 1.2.9 REQUIRED)
include(cmake/BLAS.cmake)
include(cmake/CUDA.cmake)

configure_file(cmake/config.h.in generated/config.h @ONLY)

add_executable(blamm
    src/dict.cpp src/hist.cpp src/blstools.cpp src/bls.cpp src/phylotree.cpp
    src/matrix.cpp src/pvalue.cpp src/pwmscan.cpp src/motif.cpp src/meme.cpp src/sequence.cpp src/ortho.cpp
    src/species.cpp src/settings.cpp)
target_compile_features(blamm PRIVATE cxx_std_11)
set_target_properties(blamm PROPERTIES CXX_EXTENSIONS OFF)
target_compile_definitions(blamm PRIVATE
    BLAMM_MAJOR_VERSION=${PROJECT_VERSION_MAJOR}
    BLAMM_MINOR_VERSION=${PROJECT_VERSION_MINOR}
    BLAMM_PATCH_LEVEL=${PROJECT_VERSION_PATCH})
target_include_directories(blamm PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
target_link_libraries(blamm PRIVATE BLAS::BLAS Threads::Threads ZLIB::ZLIB)
target_compile_options(blamm PRIVATE
    "$<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang>:-Wall;-Wextra>"
    "$<$<COMPILE_LANG_AND_ID:CXX,MSVC>:/W4>")

# Some C++17 libraries provide only integer to_chars. Keep the C++11 fallback.
include(CheckCXXSourceCompiles)
# Keep the feature check valid when reconfiguring with a different C++ standard.
set(_blamm_chars_probe "BLAMM_FLOAT_TO_CHARS_CXX${CMAKE_CXX_STANDARD}")
check_cxx_source_compiles([=[
    #include <charconv>
    int main() {
        char buf[64];
        std::to_chars(buf, buf + sizeof(buf), 1.25, std::chars_format::general, 17);
    }
]=] ${_blamm_chars_probe})
if(${_blamm_chars_probe})
    target_compile_definitions(blamm PRIVATE HAVE_FLOAT_TO_CHARS)
endif()

if(BLAMM_USE_MKL_BATCH)
    target_compile_definitions(blamm PRIVATE HAVE_MKL)
    target_include_directories(blamm SYSTEM PRIVATE "${BLAMM_MKL_INCLUDE_DIR}")
endif()

if(BLAMM_HAVE_CUDA)
    target_sources(blamm PRIVATE src/kernel.cu)
    target_compile_definitions(blamm PRIVATE HAVE_CUDA)
    target_link_libraries(blamm PRIVATE CUDA::cudart CUDA::cublas)
    set_target_properties(blamm PROPERTIES
        CUDA_STANDARD 11 CUDA_STANDARD_REQUIRED YES CUDA_EXTENSIONS OFF
        CUDA_RUNTIME_LIBRARY Shared)
endif()
include(cmake/FusedCUDA.cmake)

install(TARGETS blamm RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
install(FILES LICENSE DESTINATION "${CMAKE_INSTALL_DOCDIR}")
if(BLAMM_HAVE_FUSED_CUDA)
    install(FILES src/cuda/CUTLASS-LICENSE.txt DESTINATION "${CMAKE_INSTALL_DOCDIR}")
endif()

if(BUILD_TESTING)
    include(cmake/Tests.cmake)
endif()

include(cmake/BuildSummary.cmake)
