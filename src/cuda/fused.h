#ifndef BLAMM_FUSED_H
#define BLAMM_FUSED_H

#include <cuda_runtime.h>

// Select the device and check that this binary's kernel can run there.
cudaError_t initializeFused(int device, bool fp16);

cudaError_t fusedFP32GemmFilter(const float* sequence, const float* pattern,
        int height, int motifs, int k, int patternStride, int motifOffset,
        float* scoreWorkspace, const float* thresholds, int* indices,
        float* scores, int* count, int capacity, int batch);

class CudaResources;

// Device-local padded inputs for the Tensor Core candidate filter.
class FP16Inputs {
    void *pattern = nullptr, *sequence = nullptr;
    char* bases = nullptr;
    int height, stride, width;

public:
    FP16Inputs() = default;
    FP16Inputs(const FP16Inputs&) = delete;
    FP16Inputs& operator=(const FP16Inputs&) = delete;

    void prepare(CudaResources& resources, const float* weights, int rows,
                 int motifs, int h, int w);
    void upload(const char* data, size_t length);
    cudaError_t filter(int offset, int batch, int motifOffset, int motifs, int k,
                       float* workspace, const float* thresholds, int* indices,
                       int* count, int capacity) const;
};

#endif
