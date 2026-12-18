# BLAMM passes 32-bit dimensions to the BLAS Fortran interface. Detect the
# installed library's symbol directly; no Fortran compiler is needed.
if(DEFINED BLA_SIZEOF_INTEGER AND NOT BLA_SIZEOF_INTEGER STREQUAL "4")
    message(FATAL_ERROR "BLAMM requires a BLAS library with 32-bit integers (BLA_SIZEOF_INTEGER=4)")
endif()
set(BLA_SIZEOF_INTEGER 4)
find_package(BLAS REQUIRED)

include(CheckCXXSourceCompiles)
include(CMakePushCheckState)
cmake_push_check_state(RESET)
set(CMAKE_REQUIRED_LIBRARIES BLAS::BLAS)
set(BLAMM_SGEMM_SYMBOL "")
foreach(_symbol sgemm_ sgemm SGEMM SGEMM_ sgemm__ SGEMM__)
    # Include the resolved library in the cache key so changing BLAS vendors
    # does not reuse an earlier library's symbol check.
    string(MD5 _key "${BLAS_LIBRARIES};${BLAS_LINKER_FLAGS};${_symbol}")
    check_cxx_source_compiles(
        "extern \"C\" void ${_symbol}(); int main() { ${_symbol}(); }"
        BLAMM_BLAS_SYMBOL_${_key})
    if(BLAMM_BLAS_SYMBOL_${_key})
        set(BLAMM_SGEMM_SYMBOL "${_symbol}")
        break()
    endif()
endforeach()
if(NOT BLAMM_SGEMM_SYMBOL)
    message(FATAL_ERROR "The selected BLAS library does not export a supported SGEMM symbol")
endif()
message(STATUS "BLAS SGEMM symbol: ${BLAMM_SGEMM_SYMBOL}")

option(BLAMM_USE_MKL_BATCH "Use the optional oneMKL batched GEMM API" OFF)
if(BLAMM_USE_MKL_BATCH)
    find_path(BLAMM_MKL_INCLUDE_DIR mkl.h HINTS "$ENV{MKLROOT}/include" REQUIRED)
    set(CMAKE_REQUIRED_INCLUDES "${BLAMM_MKL_INCLUDE_DIR}")
    string(MD5 _key "${BLAS_LIBRARIES};${BLAS_LINKER_FLAGS};${BLAMM_MKL_INCLUDE_DIR}")
    check_cxx_source_compiles("#include <mkl.h>
        typedef char require_lp64[(sizeof(MKL_INT) == 4) ? 1 : -1];
        int main() {
            void (*volatile fn)() = reinterpret_cast<void (*)()>(&cblas_sgemm_batch);
            return fn ? 0 : 1;
        }"
        BLAMM_MKL_BATCH_${_key})
    if(NOT BLAMM_MKL_BATCH_${_key})
        message(FATAL_ERROR "BLAMM_USE_MKL_BATCH requires LP64 oneMKL headers and libraries; select them with BLA_VENDOR")
    endif()
endif()
cmake_pop_check_state()
