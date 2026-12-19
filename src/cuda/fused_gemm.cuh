/***************************************************************************************************
 * Copyright (c) 2017 - 2025 NVIDIA CORPORATION & AFFILIATES. All rights reserved.
 * SPDX-License-Identifier: BSD-3-Clause
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice, this
 * list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 * this list of conditions and the following disclaimer in the documentation
 * and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its
 * contributors may be used to endorse or promote products derived from
 * this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
 * FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 * DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
 * SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
 * CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
 * OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
 * OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 *
 **************************************************************************************************/
// Adapted from CUTLASS v3.9.2 examples/35_gemm_softmax/gemm_with_epilogue_visitor.h.
// Copyright (c) 2017 - 2025 NVIDIA CORPORATION & AFFILIATES. All rights reserved.
// SPDX-License-Identifier: BSD-3-Clause
// See CUTLASS-LICENSE.txt in this directory for the license and disclaimer.
#pragma once

#include <type_traits>
#include "cutlass/cutlass.h"
#include "cutlass/gemm/gemm.h"

// Batch offsets are independent. Split-K reduction is unsupported: filtering
// must see the final accumulator before deciding whether to emit a match.
template<class Mma, class Epilogue, class Input>
struct FusedGemm {
    using Element = Input;
    using Shape = typename Mma::Shape;
    using Visitor = typename Epilogue::Visitor;
    static int const kThreadCount = 32 * Mma::WarpCount::kCount;

    struct Params {
        cutlass::gemm::GemmCoord problem;
        typename Mma::IteratorA::Params layoutA;
        typename Mma::IteratorB::Params layoutB;
        typename Visitor::OutputTileIterator::Params layoutOutput;
        const Input *pattern, *sequence;
        float* workspace;
        typename Visitor::Params visitor;

        Params(int motifs, int height, int k, int stride, const Input* p,
               const Input* s, float* work, typename Visitor::Arguments output)
          : problem(motifs, height, k),
            layoutA(cutlass::layout::RowMajor(stride)),
            layoutB(cutlass::layout::RowMajor(height)),
            layoutOutput(cutlass::layout::RowMajor(height)),
            pattern(p), sequence(s), workspace(work), visitor(output) {}
    };

    union SharedStorage {
        typename Mma::SharedStorage mainLoop;
        struct {
            typename Epilogue::SharedStorage epilogue;
            typename Visitor::SharedStorage visitor;
        } output;
    };

    CUTLASS_DEVICE
    void operator()(Params const& p, SharedStorage& shared) {
        int motif = blockIdx.x * Mma::Shape::kM;
        int position = blockIdx.y * Mma::Shape::kN;
        int thread = threadIdx.x;
        int warp = __shfl_sync(0xffffffff, thread / 32, 0);
        int lane = thread % 32;
        typename Mma::IteratorA a(p.layoutA, const_cast<Input*>(p.pattern),
                                  {p.problem.m(), p.problem.k()}, thread, {motif, 0});
        // Each z slice starts one DNA base (four one-hot rows) later.
        const Input* sequence = p.sequence;
        if constexpr (!std::is_same_v<Input, float>)
            sequence += size_t(blockIdx.z) * 4 * p.problem.n();
        typename Mma::IteratorB b(p.layoutB, const_cast<Input*>(sequence),
                                  {p.problem.k(), p.problem.n()}, thread, {0, position});
        Mma mma(shared.mainLoop, thread, warp, lane);
        typename Mma::FragmentC accum;
        accum.clear();
        mma((p.problem.k() - 1) / Mma::Shape::kK + 1,
            accum, a, b, accum);

        Visitor visitor(p.visitor, shared.output.visitor, p.problem.mn(),
                        thread, warp, lane, p.layoutOutput, p.layoutOutput,
                        p.workspace, p.workspace, nullptr, nullptr, {motif, position}, 0);
        Epilogue epilogue(shared.output.epilogue, thread, warp, lane);
        epilogue(visitor, accum);
    }
};
