// Force a failed matrix multiplication in the CUDA worker regression test.
#include <cublas_v2.h>

extern "C" cublasStatus_t cublasSgemm(cublasHandle_t, cublasOperation_t, cublasOperation_t,
                                     int, int, int, const float*, const float*, int,
                                     const float*, int, const float*, float*, int)
{
    return CUBLAS_STATUS_EXECUTION_FAILED;
}
