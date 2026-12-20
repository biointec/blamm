# H100 NVL verification of perf/gpu-loss-filters at 0efdf0f

For the follow-up on the cutoff fix in bd136a5, see the [H100 verification report](verification.md). The measurements and diagnostic patches below describe the earlier revision.

The unmodified scanner was built for SM 90 with CUDA 12.9.1, CUTLASS 3.9.2, GCC 14.3 and oneMKL. The run used one GPU, six allocated CPUs, three workers, one BLAS thread, OMP_PROC_BIND=FALSE and local /tmp storage. The default fast count setting was used except for the explicit FP16 fallback check. The data matched all three SHA-256 digests in benchmarks/setup.sh.

Each elapsed time covers a single process including input, threshold preparation and count output. The scan used -c -t 6 -rc -pt 1e-4 --count on 2,633 JASPAR CORE 2026 profiles. The default auto backend selected fused FP32. See [individual measurements and output hashes](results.tsv) and the [reference workload](../README.md#workload). Set `BLAMM_CUDA_WORKERS=3` and select `auto`, `cublas`, `fp16` or `int8` with `BLAMM_CUDA_BACKEND`. The fallback run used `fp16` with `BLAMM_CUDA_FAST_COUNT=0`.

| Path | chr1 seconds | hg38 seconds | Throughput vs fused FP32 on hg38 |
|---|---:|---:|---:|
| Fused FP32 | 9.81 | 117.48 | 1.00× |
| cuBLAS FP32 | 15.93 | 193.95 | 0.61× |
| FP16 loss | 3.72 | 40.22 | 2.92× |
| Unsigned INT8 loss | 3.39 | 36.54 | 3.22× |

The FP16 fallback with fast counting disabled took 5.46 s on chromosome 1. The earlier master baseline (25ef908) with candidate counters took 55.45 s on hg38 with FP16. Its experimental FP16 and INT8 variants took 38.63 and 34.70 s. Single observations cannot establish a stable timing difference.

All output tables and thresholds match the reference hashes and the saved master output byte for byte. There are 134,556,472 chromosome 1 hits and 1,780,568,938 hg38 hits. The full-genome validation covers counts per motif and strand. Individual coordinates were compared only for the FP16 score fallback on the 6 Mb pilot against archived sorted fused FP32 GFF3. The pilot also matched per-strand counts for both loss filters.

All 11 CTest targets passed, including 25 CUDA cases. Compute Sanitizer memcheck reported zero errors for both filters on the targeted 1–128 base motif test. Counts and threshold files matched the CPU.

## Candidate diagnostic

Only the separate diagnostic builds included counters or modified normalization. The branch counter records candidates copied to the CPU before validation. These include padded positions and are not accepted hits. The diagnostic variant changes only the test for saturation of an individual loss to use the existing CPU acceptance predicate. See the [counter patch](counters.patch) and [diagnostic patch](normalization.patch).

| chr1 | Earlier prototype | Branch | Diagnostic with individual rejection |
|---|---:|---:|---:|
| fp16 | 136,494,655 | 148,163,673 | 136,494,655 |
| int8 | 140,592,487 | 152,296,799 | 140,592,487 |

The chromosome 1 candidate increase was 8.55% for FP16 and 8.32% for unsigned INT8 compared with the earlier prototype. The extra CPU work is reproducible. The timing impact was not measured in isolation. Both diagnostic count files and threshold files were byte-identical to the unmodified branch.

In src/pvalue.cpp at lines 235–239, moving the rejection boundary outward can leave a loss equal to the original boundary just below saturation. Such a loss can pass the GPU filter even though it fails the CPU test by itself. With nonnegative losses, adding more losses cannot turn a rejection into a hit. Consider saturating individual losses for which the CPU predicate already rejects, and retaining the conservative rounding for the others. Validate that change separately before adoption.

The small tie case from [the reproducer](reproduce-tie.sh) reproduces the effect with a uniform background and a six-base motif at p = 1/4096. Both branch filters sent 598 candidates to the CPU for 200 accepted hits. Both diagnostic filters sent 200 candidates and retained the same 200 hits. The diagnostic change was checked on this case and chromosome 1 only.

## Reproduce the tie case

Run from the repository root with the CUDA toolkit, a supported BLAS library and CUTLASS 3.9.2 available. Set `CUTLASS_ROOT` to an absolute path. Both patches apply only to the temporary copy. The script compares both GPU filters with CPU counts and thresholds.

```bash
set -eo pipefail
report="$PWD/benchmarks/h100-loss-filters"
work=$(mktemp -d /tmp/blamm-loss.XXXXXX)
git archive 0efdf0fd4f0d7ed11700eb36c0a7c7851ff40118 | tar -xf - -C "$work"
cd "$work"
git apply "$report/counters.patch"
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBLAMM_CUDA=ON \
    -DBLAMM_FUSED_CUDA=ON -DCUTLASS_ROOT="$CUTLASS_ROOT" -DCMAKE_CUDA_ARCHITECTURES=90
cmake --build build --target blamm --parallel 6
cp build/blamm original
git apply "$report/normalization.patch"
cmake --build build --target blamm --parallel 6
bash "$report/reproduce-tie.sh" ./original ./build/blamm
```
