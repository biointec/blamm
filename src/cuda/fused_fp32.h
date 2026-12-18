#ifndef BLAMM_FUSED_FP32_H
#define BLAMM_FUSED_FP32_H

#include <cuda_runtime.h>

// Select the device and check that this binary's kernel can run there.
cudaError_t initializeFusedFP32(int device);

cudaError_t fusedFP32GemmFilter(const float* sequence, const float* pattern,
        int height, int motifs, int k, int patternStride, int motifOffset,
        float* scoreWorkspace, const float* thresholds, int* indices,
        float* scores, int* count, int capacity);

#endif
