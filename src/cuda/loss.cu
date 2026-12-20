// SPDX-License-Identifier: GPL-3.0-or-later
// Tensor Core candidate filters for theoretical counts. The CPU still makes
// the acceptance decision using the original double-precision loss table.
#include "loss.h"
#include "resources.h"
#include <cuda_fp16.h>
#include <cmath>
#include <type_traits>
#include <vector>

namespace {

// Check the compiled image, including a possible JIT from older PTX. Checking
// the physical device alone could dispatch to a kernel compiled for SM 75.
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
__device__ const int hasLossMma = 1;
#else
__device__ const int hasLossMma = 0;
#endif

// Store four one-hot values per base in one U8 word or two FP16 words.
// All ones in unused positions suppress most invalid candidates. The host
// checks sequence boundaries independently of this padding.
template<bool Integer>
__global__ void encode(const char* bases, int length, unsigned* sequence,
                       int height, int width, int total) {
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= total) return;
    int column = index / height;
    int pos = (index % height) * width + column;
    int c = pos < length ? (bases[pos] & ~32) : 0;
    if constexpr (Integer) {
        sequence[index] = c == 'A' ? 1u : c == 'C' ? 256u : c == 'G' ? 65536u :
                          c == 'T' ? 0x01000000u : 0x01010101u;
    } else {
        constexpr unsigned one = 0x3c00u; // binary16 1.0
        bool pad = c != 'A' && c != 'C' && c != 'G' && c != 'T';
        int dest = index + column * height;
        sequence[dest] = pad ? 0x3c003c00u : c == 'A' ? one : c == 'C' ? one << 16 : 0;
        sequence[dest + height] = pad ? 0x3c003c00u : c == 'G' ? one : c == 'T' ? one << 16 : 0;
    }
}

template<class T>
__device__ __forceinline__ void mma(T* d, const unsigned* a, const unsigned* b) {
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
    if constexpr (std::is_same_v<T, int>) {
        asm("mma.sync.aligned.m16n8k32.row.col.s32.u8.u8.s32 "
            "{%0,%1,%2,%3},{%4,%5,%6,%7},{%8,%9},{%0,%1,%2,%3};"
            : "+r"(d[0]), "+r"(d[1]), "+r"(d[2]), "+r"(d[3])
            : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1]));
    } else {
        asm("mma.sync.aligned.m16n8k16.row.col.f32.f16.f16.f32 "
            "{%0,%1,%2,%3},{%4,%5,%6,%7},{%8,%9},{%0,%1,%2,%3};"
            : "+f"(d[0]), "+f"(d[1]), "+f"(d[2]), "+f"(d[3])
            : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1]));
    }
#else
    __trap(); // Never dispatched by initializeLossFilter.
#endif
}

// Each warp covers two 16-row motif fragments and four 8-column sequence
// fragments. Lane groups of four share a row. Each lane accumulates two
// adjacent columns for that row and the row eight positions below it.
template<class T, int Steps>
__global__ void filterLoss(const unsigned* __restrict__ pattern, const unsigned* __restrict__ sequence,
                           int motifs, int height, int start, int stride, int steps,
                           int* indices, int* count, int capacity) {
    constexpr bool integer = std::is_same_v<T, int>;
    constexpr int words = integer ? 1 : 2;
    constexpr T limit = integer ? 255 : 256;
    int lane = threadIdx.x % 32, group = lane / 4, part = lane % 4;
    int row = blockIdx.x * 32 + group;
    int col = blockIdx.y * LossInputs::rowBlock + (threadIdx.x / 32) * 32;
    T sums[2][4][4] = {};
    #pragma unroll
    for (int k = 0; k < (Steps ? Steps : steps); ++k) {
        unsigned a[2][4], b[4][2];
        #pragma unroll
        for (int i = 0; i < 2; ++i) {
            const unsigned* p = pattern + (start + row + 16 * i) * stride + k * 8 + part;
            a[i][0] = p[0]; a[i][1] = p[8 * stride];
            a[i][2] = p[4]; a[i][3] = p[8 * stride + 4];
        }
        #pragma unroll
        for (int j = 0; j < 4; ++j) {
            const unsigned* q = sequence + (blockIdx.z * words + k * 8 + part) * height + col + group + j * 8;
            b[j][0] = q[0]; b[j][1] = q[4 * height];
        }
        #pragma unroll
        for (int i = 0; i < 2; ++i)
            #pragma unroll
            for (int j = 0; j < 4; ++j)
                mma(sums[i][j], a[i], b[j]);
    }

    // Filter in registers and reuse the fused scanner's packed index layout
    // and dense-batch retry. The caller bounds batch * height * motifs.
    #pragma unroll
    for (int i = 0; i < 2; ++i) {
        #pragma unroll
        for (int j = 0; j < 4; ++j) {
            T* x = sums[i][j];
            if (min(min(x[0], x[1]), min(x[2], x[3])) >= limit) continue;
            #pragma unroll
            for (int l = 0; l < 4; ++l) {
                int motif = row + 16 * i + (l / 2) * 8;
                if (motif < motifs && x[l] < limit) {
                    int n = atomicAdd(count, 1);
                    if (n < capacity)
                        indices[n] = blockIdx.z * (capacity / 2) + (start + motif) * height +
                                     col + j * 8 + 2 * part + l % 2;
                }
            }
        }
    }
}

template<class T>
cudaError_t launch(const unsigned* pattern, const unsigned* sequence, int height, int groups,
                   int batch, int start, int motifs, int k, int* indices, int* count, int capacity) {
    constexpr int words = std::is_same_v<T, int> ? 1 : 2;
    int stride = groups * 8 * words;
    int steps = (k * words + 31) / 32;
    dim3 grid((motifs + 31) / 32, height / LossInputs::rowBlock, batch);
    // Specialize the two most common short widths. Zero-padded motif storage
    // allows rounding the loop bound up to the next eight DNA positions.
    if (k <= 32)
        filterLoss<T, words><<<grid, 128>>>(pattern, sequence, motifs, height, start, stride,
                                            steps, indices, count, capacity);
    else if (k <= 64)
        filterLoss<T, 2 * words><<<grid, 128>>>(pattern, sequence, motifs, height, start, stride,
                                                steps, indices, count, capacity);
    else
        filterLoss<T, 0><<<grid, 128>>>(pattern, sequence, motifs, height, start, stride,
                                        steps, indices, count, capacity);
    return cudaGetLastError();
}
} // namespace

cudaError_t initializeLossFilter(int device) {
    cudaError_t status = cudaSetDevice(device);
    if (status != cudaSuccess) return status;
    int supported = 0;
    status = cudaMemcpyFromSymbol(&supported, hasLossMma, sizeof(supported));
    if (status != cudaSuccess) return status;
    return supported ? cudaSuccess : cudaErrorNotSupported;
}

void LossInputs::prepare(CudaResources& resources, const double* normalized, int motifs, int rows,
                         int h, int w, bool useInt8) {
    height = h;
    width = w;
    integer = useInt8;
    groups = (rows + 31) / 32;
    int stride = groups * (integer ? 8 : 16);
    // Pad the final 32-motif tile so all lanes can load unconditionally.
    std::vector<unsigned> packed(size_t(motifs + 31) * stride, 0);
    for (int m = 0; m < motifs; ++m) {
        for (int i = 0; i < rows; ++i) {
            double loss = normalized[m * rows + i];
            if (integer) {
                unsigned value = static_cast<unsigned>(loss * 255);
                packed[m * stride + i / 4] |= value << (8 * (i % 4));
            } else {
                // Floor to a binary grid, then round down again to half.
                // At most 128 terms of at most 2^17 grid units each fit
                // exactly in the FP32 significand, in any reduction order.
                float grid = float(std::floor(loss * 131072) / 512);
                __half_raw value = __float2half_rd(grid);
                packed[m * stride + i / 2] |= unsigned(value.x) << (16 * (i % 2));
            }
        }
    }
    pattern = resources.allocate<unsigned>(packed.size(), "cudaMalloc loss motifs");
    checkCuda(cudaMemcpy(pattern, packed.data(), packed.size() * sizeof(unsigned), cudaMemcpyHostToDevice),
              "cudaMemcpy loss motifs");
    size_t positions = size_t(width + groups * 8) * height;
    sequence = resources.allocate<unsigned>(positions * (integer ? 1 : 2), "cudaMalloc loss sequence");
    bases = resources.allocate<char>(size_t(width) * height + rows / 4 - 1, "cudaMalloc loss bases");
}

void LossInputs::upload(const char* data, size_t length) {
    checkCuda(cudaMemcpy(bases, data, length, cudaMemcpyHostToDevice), "cudaMemcpy loss bases");
    int total = height * (width + groups * 8);
    if (integer)
        encode<true><<<(total + 255) / 256, 256>>>(bases, length, sequence, height, width, total);
    else
        encode<false><<<(total + 255) / 256, 256>>>(bases, length, sequence, height, width, total);
    checkCuda(cudaGetLastError(), "Loss sequence encoding");
}

cudaError_t LossInputs::filter(int offset, int batch, int start, int motifs, int k,
                               int* indices, int* count, int capacity) const {
    if (integer)
        return launch<int>(pattern, sequence + offset * height, height, groups, batch,
                           start, motifs, k, indices, count, capacity);
    return launch<float>(pattern, sequence + 2 * offset * height, height, groups, batch,
                         start, motifs, k, indices, count, capacity);
}
