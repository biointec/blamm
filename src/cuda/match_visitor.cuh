#pragma once
#include "cutlass/cutlass.h"

template <typename Iterator, bool CandidatesOnly>
class MatchVisitor {
public:
    using OutputTileIterator = Iterator;
    using ElementOutput = float;
    using ElementAccumulator = float;
    using ElementNorm = float;
    using ElementSum = float;
    static int const kIterations = Iterator::kIterations;
    static int const kElementsPerAccess = Iterator::kElementsPerAccess;
    using AccumulatorFragment = cutlass::Array<float, kElementsPerAccess>;
    struct Arguments {
        const float* thresholds;
        float* scores;
        int* indices;
        int* count;
        int height, motifOffset, capacity, batchStride;
    };
    struct Params : Arguments {
        CUTLASS_HOST_DEVICE Params() {}
        CUTLASS_HOST_DEVICE Params(Arguments const& args) : Arguments(args) {}
    };
    struct SharedStorage {};

private:
    Params const& params_;
    cutlass::MatrixCoord extent_;
    Iterator iterator_;

public:
    CUTLASS_DEVICE
    MatchVisitor(Params const& params, SharedStorage&, cutlass::MatrixCoord const& extent,
                 int thread, int, int, typename Iterator::Params, typename Iterator::Params paramsD,
                 float*, float* ptrD, float*, float*,
                 cutlass::MatrixCoord const& blockOffset, int)
      : params_(params), extent_(extent), iterator_(paramsD, ptrD, extent, thread, blockOffset) {}

    CUTLASS_DEVICE void set_k_partition(int, int) {}
    CUTLASS_DEVICE void set_batch_index(int) {}
    CUTLASS_DEVICE void begin_epilogue() {}
    CUTLASS_DEVICE void begin_step(int) {}
    CUTLASS_DEVICE void begin_row(int) {}
    CUTLASS_DEVICE void end_row(int) {}
    CUTLASS_DEVICE void end_step(int) { ++iterator_; }
    CUTLASS_DEVICE void end_epilogue() {}

    CUTLASS_DEVICE
    void visit(int, int, int, int fragment, AccumulatorFragment const& accum) {
        auto coordinate = iterator_.thread_start() + Iterator::ThreadMap::iteration_offset(fragment);
        // Compute P^T * S^T: rows are motifs, columns are sequence positions.
        if (coordinate.row() >= extent_.row()) return;
        int motif = params_.motifOffset + coordinate.row();
        float threshold = params_.thresholds[motif];
        CUTLASS_PRAGMA_UNROLL
        for (int i = 0; i < kElementsPerAccess; ++i) {
            int position = coordinate.column() + i;
            if (position < params_.height && accum[i] >= threshold) {
                int slot = atomicAdd(params_.count, 1);
                // Overfull batches are discarded and retried by the host.
                if (slot < params_.capacity) {
                    int index = motif * params_.height + position;
                    if constexpr (CandidatesOnly)
                        index += blockIdx.z * params_.batchStride;
                    else
                        params_.scores[slot] = accum[i];
                    params_.indices[slot] = index;
                }
            }
        }
    }
};
