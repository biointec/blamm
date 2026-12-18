// SPDX-License-Identifier: GPL-3.0-or-later
#include "blas_threads.h"

#include <iostream>
#include <thread>

#ifdef BLAMM_OPENBLAS_THREADS
extern "C" int openblas_get_num_threads();
#elif defined(BLAMM_MKL_DOMAIN_THREADS)
extern "C" int MKL_Domain_Get_Max_Threads(int);
#else
extern "C" int MKL_Get_Max_Threads();
#endif

int main()
{
        configureBlasThreads();
        int count = 0;
        std::thread worker([&] {
#ifdef BLAMM_OPENBLAS_THREADS
                count = openblas_get_num_threads();
#elif defined(BLAMM_MKL_DOMAIN_THREADS)
                count = MKL_Domain_Get_Max_Threads(blammMklBlasDomain);
#else
                count = MKL_Get_Max_Threads();
#endif
        });
        worker.join();
        std::cout << "BLAS threads per worker: " << count << '\n';
        return count == 1 ? 0 : 1;
}
