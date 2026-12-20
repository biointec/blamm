// Fail just the first multiplication. The remaining workers could otherwise
// finish the entire input before the original exception reaches the caller.
#include <atomic>
#include <cublas_v2.h>
#include <dlfcn.h>

extern "C" cublasStatus_t cublasSgemm(cublasHandle_t handle, cublasOperation_t opA, cublasOperation_t opB,
                                     int m, int n, int k, const float* alpha, const float* a, int lda,
                                     const float* b, int ldb, const float* beta, float* c, int ldc)
{
    static std::atomic<bool> first{true};
    if (first.exchange(false))
        return CUBLAS_STATUS_EXECUTION_FAILED;
    static auto real = reinterpret_cast<decltype(&cublasSgemm)>(dlsym(RTLD_NEXT, "cublasSgemm_v2"));
    if (!real)
        return CUBLAS_STATUS_NOT_INITIALIZED;
    return real(handle, opA, opB, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}
