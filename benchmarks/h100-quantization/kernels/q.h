#pragma once
#include "resources.h"
#include <vector>
struct Quant {
    bool fp8, halfMode;
    unsigned *a, *b;
    char *bases;
    int h, w, groups;
    void prepare(CudaResources& r, const std::vector<double>& normalized, int motifs, int rows, int height, int width, bool useFp8);
    void upload(const char* s, int len);
    cudaError_t filter(int offset,int steps,int start,int m,int k,int* idx,int* count,int cap) const;
};
