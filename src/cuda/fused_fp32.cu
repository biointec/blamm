// Full FP32 GEMM with thresholding and match compaction in the epilogue.
#include "fused_fp32.h"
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
using Visitor = MatchVisitor<typename DefaultKernel::Epilogue::OutputTileIterator>;
using Epilogue = typename cutlass::epilogue::threadblock::EpilogueWithVisitorFromExistingEpilogue<
    Visitor, typename DefaultKernel::Epilogue>::Epilogue;
using Kernel = FusedGemm<typename DefaultKernel::Mma, Epilogue>;
} // namespace

cudaError_t initializeFusedFP32(int device) {
    cudaError_t status = cudaSetDevice(device);
    if (status != cudaSuccess) return status;
    cudaDeviceProp prop;
    status = cudaGetDeviceProperties(&prop, device);
    if (status != cudaSuccess) return status;
    // CUTLASS v3.9.2's supported architecture baseline is Volta.
    if (prop.major < 7) return cudaErrorNotSupported;
    cudaFuncAttributes attributes;
    status = cudaFuncGetAttributes(&attributes, cutlass::Kernel<Kernel>);
    if (status != cudaSuccess) return status;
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

cudaError_t fusedFP32GemmFilter(const float* sequence, const float* pattern,
        int height, int motifs, int k, int patternStride, int motifOffset,
        float* scoreWorkspace, const float* thresholds, int* indices,
        float* scores, int* count, int capacity) {
    if (height <= 0 || motifs <= 0 || k <= 0 || patternStride < k || motifOffset < 0 ||
        height > Shape::kN * 65535 ||
        (static_cast<long long>(motifOffset) + motifs) * height >
            std::numeric_limits<int>::max() ||
        static_cast<long long>(height) * motifs > capacity)
        return cudaErrorInvalidValue;
    Visitor::Arguments output{thresholds, scores, indices, count, height, motifOffset, capacity};
    Kernel::Params params(motifs, height, k, patternStride, pattern, sequence, scoreWorkspace, output);
    dim3 grid((motifs - 1) / Shape::kM + 1, (height - 1) / Shape::kN + 1);
    cutlass::Kernel<Kernel><<<grid, Kernel::kThreadCount, sizeof(Kernel::SharedStorage)>>>(params);
    return cudaGetLastError();
}
