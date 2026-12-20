// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <cuda_runtime.h>

class CudaResources;

// Select the device and check the architecture of the loaded CUDA image.
cudaError_t initializeLossFilter(int device);

// A warp computes a 32 x 32 tile. Four warps cover 128 sequence rows.
class LossInputs {
    unsigned *pattern = nullptr, *sequence = nullptr;
    char* bases = nullptr;
    int height, width, groups;
    bool integer;

public:
    static constexpr int rowBlock = 128;
    static constexpr int maxLength = 128;

    void prepare(CudaResources& resources, const double* normalized, int motifs, int rows,
                 int h, int w, bool useInt8);
    void upload(const char* data, size_t length);
    cudaError_t filter(int offset, int batch, int motifOffset, int motifs, int k,
                       int* indices, int* count, int capacity) const;
};
