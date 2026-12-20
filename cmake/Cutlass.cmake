# Only the headers are needed. Never configure the downloaded project.
function(blamm_download_cutlass url sha256 directory)
    set(archive "${directory}/cutlass-3.9.2.tar.gz")
    file(MAKE_DIRECTORY "${directory}")
    message(STATUS "Downloading CUTLASS 3.9.2")
    # EXPECTED_HASH makes a mismatch fatal even in AUTO mode. Check the
    # digest separately so an unavailable dependency can fall back to cuBLAS.
    file(DOWNLOAD "${url}" "${archive}" STATUS status TLS_VERIFY ON
         TIMEOUT 120 INACTIVITY_TIMEOUT 15)
    list(GET status 0 code)
    if(code EQUAL 0)
        file(SHA256 "${archive}" actual)
    endif()
    if(NOT code EQUAL 0)
        list(GET status 1 error)
        set(_blamm_fused_reason "CUTLASS download failed: ${error}" PARENT_SCOPE)
    elseif(NOT actual STREQUAL sha256)
        set(_blamm_fused_reason "CUTLASS archive failed SHA-256 verification" PARENT_SCOPE)
    else()
        execute_process(COMMAND "${CMAKE_COMMAND}" -E tar xzf "${archive}"
                        cutlass-3.9.2/include cutlass-3.9.2/LICENSE.txt
                        WORKING_DIRECTORY "${directory}" RESULT_VARIABLE result)
        if(result EQUAL 0)
            set(_blamm_fused_reason "" PARENT_SCOPE)
        else()
            set(_blamm_fused_reason "could not extract CUTLASS 3.9.2" PARENT_SCOPE)
        endif()
    endif()
    file(REMOVE "${archive}")
endfunction()

function(blamm_find_cutlass)
    set(deps "${PROJECT_BINARY_DIR}/_deps")
    set(cached "${deps}/cutlass-3.9.2/include")
    # An explicit root is authoritative, even on a previously configured build.
    if(NOT CUTLASS_ROOT)
        set(CUTLASS_ROOT "$ENV{CUTLASS_ROOT}")
    endif()
    if(CUTLASS_ROOT)
        set(candidates "${CUTLASS_ROOT}/include")
    else()
        find_path(_blamm_system_cutlass cutlass/version.h NO_CACHE)
        set(candidates "${PROJECT_SOURCE_DIR}/third_party/cutlass/include"
                       "${_blamm_system_cutlass}" "${cached}")
    endif()
    foreach(dir IN LISTS candidates)
        if(EXISTS "${dir}/cutlass/version.h" AND EXISTS "${dir}/cutlass/cutlass.h"
           AND EXISTS "${dir}/cute/tensor.hpp")
            file(READ "${dir}/cutlass/version.h" version)
            if(version MATCHES "#define CUTLASS_MAJOR 3[\r\n]" AND
               version MATCHES "#define CUTLASS_MINOR 9[\r\n]" AND
               version MATCHES "#define CUTLASS_PATCH 2[\r\n]")
                set(BLAMM_CUTLASS_INCLUDE_DIR "${dir}" PARENT_SCOPE)
                return()
            endif()
        endif()
    endforeach()

    if(CUTLASS_ROOT)
        set(_blamm_fused_reason "CUTLASS_ROOT must point to a CUTLASS 3.9.2 checkout" PARENT_SCOPE)
    elseif(NOT BLAMM_FETCH_CUTLASS OR FETCHCONTENT_FULLY_DISCONNECTED)
        set(_blamm_fused_reason "CUTLASS 3.9.2 not found and downloads disabled" PARENT_SCOPE)
    else()
        blamm_download_cutlass(
            "https://codeload.github.com/NVIDIA/cutlass/tar.gz/refs/tags/v3.9.2"
            "4b97bd6cece9701664eec3a634a1f2f2061d85bf76d843fa5799e1a692b4db0d"
            "${deps}")
        if(_blamm_fused_reason)
            set(_blamm_fused_reason "${_blamm_fused_reason}" PARENT_SCOPE)
        else()
            set(BLAMM_CUTLASS_INCLUDE_DIR "${cached}" PARENT_SCOPE)
        endif()
    endif()
endfunction()
