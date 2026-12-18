// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef BLAMM_BLAS_THREADS_H
#define BLAMM_BLAS_THREADS_H

#include <config.h>

// Neither OpenBLAS nor oneMKL headers are required for ordinary SGEMM builds.
#ifdef BLAMM_OPENBLAS_THREADS
extern "C" void openblas_set_num_threads(int);
#elif defined(BLAMM_MKL_THREADS)
extern "C" void MKL_Set_Num_Threads(int);
#ifdef BLAMM_MKL_DOMAIN_THREADS
extern "C" int MKL_Domain_Set_Num_Threads(int, int);
constexpr int blammMklBlasDomain = 1; // MKL_DOMAIN_BLAS in mkl_types.h
#endif
#endif

// Call once before creating any workers. The vendor setters are process-wide.
inline void configureBlasThreads()
{
#ifdef BLAMM_OPENBLAS_THREADS
        openblas_set_num_threads(1);
#elif defined(BLAMM_MKL_THREADS)
        MKL_Set_Num_Threads(1);
#ifdef BLAMM_MKL_DOMAIN_THREADS
        // An explicit MKL_DOMAIN_NUM_THREADS setting takes precedence over
        // the general limit unless the BLAS domain is set as well.
        MKL_Domain_Set_Num_Threads(1, blammMklBlasDomain);
#endif
#endif
}

#endif
