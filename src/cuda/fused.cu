// FP32 and mixed-precision GEMM with thresholding and match compaction in the epilogue.
#include "fused.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <vector>
#include <cuda_fp16.h>
#include <limits>
#include <cuda_runtime.h>
#include "cutlass/cutlass.h"
#include "cutlass/device_kernel.h"
#include "cutlass/gemm/kernel/default_gemm.h"
#include "cutlass/gemm/device/default_gemm_configuration.h"
#include "cutlass/epilogue/thread/linear_combination.h"
#include "cutlass/epilogue/threadblock/epilogue_with_visitor.h"
#include "fused_gemm.cuh"

#include "match_visitor.cuh"

namespace {

using RowMajor = cutlass::layout::RowMajor;
using Shape = cutlass::gemm::GemmShape<128, 128, 8>;
using WarpShape = cutlass::gemm::GemmShape<32, 64, 8>;
using InstructionShape = cutlass::gemm::GemmShape<1, 1, 1>;
using Swizzle = cutlass::gemm::threadblock::GemmBatchedIdentityThreadblockSwizzle;
using OutputOp = cutlass::epilogue::thread::LinearCombination<float, 1, float, float>;
using DefaultKernel = typename cutlass::gemm::kernel::DefaultGemm<
    float, RowMajor, 1, float, RowMajor, 1, float, RowMajor, float,
    cutlass::arch::OpClassSimt, cutlass::arch::Sm50,
    Shape, WarpShape, InstructionShape, OutputOp, Swizzle, 2, true,
    cutlass::arch::OpMultiplyAdd, cutlass::gemm::SharedMemoryClearOption::kNone>::GemmKernel;
using TensorKernel = typename cutlass::gemm::kernel::DefaultGemm<
    cutlass::half_t, RowMajor, 8, cutlass::half_t, RowMajor, 8, float, RowMajor, float,
    cutlass::arch::OpClassTensorOp, cutlass::arch::Sm75,
    cutlass::gemm::GemmShape<128, 128, 32>, cutlass::gemm::GemmShape<64, 64, 32>,
    cutlass::gemm::GemmShape<16, 8, 8>,
    cutlass::epilogue::thread::LinearCombination<float, 4, float, float>, Swizzle, 2, true,
    cutlass::arch::OpMultiplyAdd, cutlass::gemm::SharedMemoryClearOption::kNone>::GemmKernel;

template<class Base, class Input>
using Filter = FusedGemm<typename Base::Mma,
    typename cutlass::epilogue::threadblock::EpilogueWithVisitorFromExistingEpilogue<
        MatchVisitor<typename Base::Epilogue::OutputTileIterator, !std::is_same_v<Input, float>>,
        typename Base::Epilogue>::Epilogue,
    Input>;
using FP32 = Filter<DefaultKernel, float>;
using FP16 = Filter<TensorKernel, cutlass::half_t>;

template<class Kernel>
cudaError_t checkKernel(const cudaDeviceProp& prop, int minArch) {
    if (10 * prop.major + prop.minor < minArch) return cudaErrorNotSupported;
    cudaFuncAttributes attributes;
    cudaError_t status = cudaFuncGetAttributes(&attributes, cutlass::Kernel<Kernel>);
    if (status != cudaSuccess) return status;
    // A binary built only for older targets can also run via PTX JIT.
    if (std::is_same_v<Kernel, FP16> && attributes.ptxVersion < minArch) return cudaErrorNotSupported;
    if (attributes.maxThreadsPerBlock < Kernel::kThreadCount)
        return cudaErrorLaunchOutOfResources;
    int bytes = sizeof(typename Kernel::SharedStorage);
    if (bytes > int(prop.sharedMemPerBlock)) {
        if (bytes > int(prop.sharedMemPerBlockOptin)) return cudaErrorLaunchOutOfResources;
        status = cudaFuncSetAttribute(cutlass::Kernel<Kernel>,
                                     cudaFuncAttributeMaxDynamicSharedMemorySize, bytes);
        if (status != cudaSuccess) return status;
    }
    int blocks = 0;
    status = cudaOccupancyMaxActiveBlocksPerMultiprocessor(
        &blocks, cutlass::Kernel<Kernel>, Kernel::kThreadCount, bytes);
    if (status != cudaSuccess) return status;
    return blocks ? cudaSuccess : cudaErrorLaunchOutOfResources;
}

int aligned(int n) { return (n + 7) & ~7; }

template<class Kernel>
cudaError_t launch(const typename Kernel::Element* sequence, const typename Kernel::Element* pattern,
        int height, int motifs, int k, int patternStride, int motifOffset,
        float* scoreWorkspace, const float* thresholds, int* indices,
        float* scores, int* count, int capacity, int batch) {
    using Shape = typename Kernel::Shape;
    using Visitor = typename Kernel::Visitor;
    if (height <= 0 || motifs <= 0 || k <= 0 || patternStride < k || motifOffset < 0 ||
        height > Shape::kN * 65535 ||
        (static_cast<long long>(motifOffset) + motifs) * height >
            std::numeric_limits<int>::max() ||
        static_cast<long long>(height) * motifs > capacity)
        return cudaErrorInvalidValue;
    // The occurrence buffer holds two full matrices. Each z slice needs
    // a distinct range of indices even when only a few hits are written.
    typename Visitor::Arguments output{thresholds, scores, indices, count, height, motifOffset,
                                       capacity, batch > 1 ? capacity / 2 : 0};
    int pitch = std::is_same_v<Kernel, FP16> ? aligned(height) : height;
    typename Kernel::Params params(motifs, pitch, k, patternStride, pattern, sequence, scoreWorkspace, output);
    dim3 grid((motifs - 1) / Shape::kM + 1, (height - 1) / Shape::kN + 1, batch);
    cutlass::Kernel<Kernel><<<grid, Kernel::kThreadCount, sizeof(typename Kernel::SharedStorage)>>>(params);
    return cudaGetLastError();
}

void check(cudaError_t status) {
    if (status != cudaSuccess)
        throw std::runtime_error(std::string("FP16 CUDA: ") + cudaGetErrorString(status));
}

// Pack eight half elements per 128-bit CUTLASS load. Padded sequence rows
// are masked in the visitor and the last unused base is multiplied by zero.
__global__ void encode(const char* bases, size_t length, int width, int height,
                       int pitch, size_t total, __half* matrix) {
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= total) return;
    int row = i % pitch;
    size_t col = i / pitch;
    size_t pos = size_t(row) * width + col;
    char base = row < height && pos < length ? bases[pos] : 0;
    base &= ~32; // ASCII uppercase
    __half* out = matrix + 4 * col * pitch + row;
    out[0] = __float2half(base == 'A');
    out[pitch] = __float2half(base == 'C');
    out[2 * pitch] = __float2half(base == 'G');
    out[3 * pitch] = __float2half(base == 'T');
}
} // namespace

cudaError_t initializeFused(int device, bool fp16) {
    cudaError_t status = cudaSetDevice(device);
    if (status != cudaSuccess) return status;
    cudaDeviceProp prop;
    status = cudaGetDeviceProperties(&prop, device);
    if (status != cudaSuccess) return status;
    return fp16 ? checkKernel<FP16>(prop, 75) : checkKernel<FP32>(prop, 70);
}

cudaError_t fusedFP32GemmFilter(const float* sequence, const float* pattern,
        int height, int motifs, int k, int patternStride, int motifOffset,
        float* scoreWorkspace, const float* thresholds, int* indices,
        float* scores, int* count, int capacity, int batch) {
    return launch<FP32>(sequence, pattern, height, motifs, k, patternStride, motifOffset,
                        scoreWorkspace, thresholds, indices, scores, count, capacity, batch);
}

FP16Inputs::~FP16Inputs() {
    if (pattern) cudaFree(pattern);
    if (sequence) cudaFree(sequence);
    if (bases) cudaFree(bases);
}

void FP16Inputs::prepare(const float* weights, int rows, int motifs, int h, int w) {
    stride = aligned(rows);
    height = h;
    width = w;
    std::vector<__half> packed(size_t(stride) * motifs, __float2half(0));
    for (int j = 0; j < motifs; ++j) {
        const float* pwm = weights + size_t(j) * rows;
        // A one-hot window adds at most one weight per base. Round upwards
        // on a common binary grid so partial sums fit exactly in FP32, even
        // if the Tensor Core reduction changes the order of addition.
        double peak = 0;
        for (int i = 0; i < rows; ++i)
            peak = std::max(peak, std::abs(double(pwm[i])));
        // Start at the smallest normal half. Reserve two bits of the
        // 24-bit FP32 significand for rounding up to the grid and to half.
        double step = 0x1p-14;
        while (peak * (rows / 4) > step * 0x1p22) step *= 2;
        double roundedPeak = 0;
        for (int i = 0; i < rows; ++i) {
            float upper = float(std::ceil(pwm[i] / step) * step);
            __half value = __float2half_ru(upper);
            packed[size_t(j) * stride + i] = value;
            roundedPeak = std::max(roundedPeak, std::abs(double(__half2float(value))));
        }
        if (roundedPeak * (rows / 4) > step * 0x1p24)
            throw std::runtime_error("Motif exceeds exact FP16 filter range. Use the fused FP32 backend.");
    }
    const size_t bytes = packed.size() * sizeof(__half);
    check(cudaMalloc(&pattern, bytes));
    check(cudaMemcpy(pattern, packed.data(), bytes, cudaMemcpyHostToDevice));
    check(cudaMalloc(&bases, size_t(width) * height + rows / 4 - 1));
    check(cudaMalloc(&sequence, (size_t(width - 1) * 4 + stride) * aligned(height) * sizeof(__half)));
}

void FP16Inputs::upload(const char* data, size_t length) {
    check(cudaMemcpy(bases, data, length, cudaMemcpyHostToDevice));
    size_t total = size_t(aligned(height)) * (width - 1 + stride / 4);
    encode<<<(total + 255) / 256, 256>>>(bases, length, width, height, aligned(height),
                                        total, static_cast<__half*>(sequence));
    check(cudaGetLastError());
}

cudaError_t FP16Inputs::filter(int offset, int batch, int motifOffset, int motifs, int k,
        float* workspace, const float* thresholds, int* indices, int* count, int capacity) const {
    return launch<FP16>(static_cast<cutlass::half_t*>(sequence) + size_t(offset) * 4 * aligned(height),
                        static_cast<cutlass::half_t*>(pattern) + size_t(motifOffset) * stride,
                        height, motifs, aligned(k), stride, motifOffset,
                        workspace, thresholds, indices, nullptr, count, capacity, batch);
}
