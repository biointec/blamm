#ifndef BLAMM_CUDA_RESOURCES_H
#define BLAMM_CUDA_RESOURCES_H

#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <stdexcept>
#include <string>
#include <vector>

inline void checkCuda(cudaError_t status, const char* operation) {
    if (status != cudaSuccess)
        throw std::runtime_error(std::string(operation) + " failed: " + cudaGetErrorString(status));
}

inline void checkBlas(cublasStatus_t status, const char* operation) {
    if (status == CUBLAS_STATUS_SUCCESS) return;
    std::string message = std::string(operation) + " failed (cuBLAS status " +
                          std::to_string(int(status)) + ")";
#if CUBLAS_VER_MAJOR >= 12
    message += std::string(": ") + cublasGetStatusString(status);
#endif
    throw std::runtime_error(message);
}

// One owner per GPU worker. Check cleanup on success and preserve the original
// exception if setup or scanning fails partway through.
class CudaResources {
    std::vector<void*> allocations;
    cublasHandle_t handle = nullptr;

public:
    CudaResources() = default;
    CudaResources(const CudaResources&) = delete;
    CudaResources& operator=(const CudaResources&) = delete;

    ~CudaResources() {
        for (void* ptr : allocations)
            if (ptr) cudaFree(ptr);
        if (handle) cublasDestroy(handle);
    }

    cublasHandle_t createBlas() {
        cublasHandle_t result = nullptr;
        checkBlas(cublasCreate(&result), "cublasCreate");
        handle = result;
        return handle;
    }

    template<typename T>
    T* allocate(size_t count, const char* operation) {
        allocations.push_back(nullptr);
        void* ptr = nullptr;
        checkCuda(cudaMalloc(&ptr, count * sizeof(T)), operation);
        allocations.back() = ptr;
        return static_cast<T*>(ptr);
    }

    void close() {
        while (!allocations.empty()) {
            void* ptr = allocations.back();
            allocations.pop_back();
            checkCuda(cudaFree(ptr), "cudaFree");
        }
        if (handle) {
            cublasStatus_t status = cublasDestroy(handle);
            handle = nullptr;
            checkBlas(status, "cublasDestroy");
        }
    }
};

#endif
