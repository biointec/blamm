# H100 verification of the cutoff fix at bd136a5

**The excess candidates at cutoff ties are resolved on the tested inputs.** Both loss filters reproduced the A100 diagnostic candidate totals on chromosome 1 and hg38. All six H100 runs matched the [previous H100 count and threshold files](results.tsv) byte for byte. The full genome produced 1,780,568,938 hits and chromosome 1 produced 134,556,472.

## Results

| Input | GPU path | Before (s) | After (s) | Candidates after fix | Candidates avoided |
|---|---|---:|---:|---:|---:|
| chr1 | FP16 | 3.72 | 3.53 | 136,494,655 | 11,669,018 |
| chr1 | Unsigned INT8 | 3.39 | 3.22 | 140,592,487 | 11,704,312 |
| hg38 | FP16 | 40.22 | 38.38 | 1,806,484,529 | 153,532,259 |
| hg38 | Unsigned INT8 | 36.54 | 34.60 | 1,859,011,103 | 153,724,604 |
| chr1 | Fused FP32 | 9.81 | 9.88 | — | — |
| chr1 | cuBLAS FP32 | 15.93 | 15.54 | — | — |

The [individual measurements](verification.tsv) compare H100 wall times from 0efdf0f and bd136a5. Each time covers one invocation including input, threshold preparation and output. The new FP16 and INT8 measurements include [candidate counters](counters.patch) that print one total per worker. Earlier H100 timings and both new FP32 checks used uninstrumented builds. Small timing differences may vary between runs.

Candidates are packed indices copied to the CPU before validation, including padding. The previous whole-genome candidate counts come from the [A100 counter runs](../a100-loss-filters/candidates.tsv). The previous chromosome 1 totals also match the earlier H100 measurements. The reductions compare those baselines with sums from three H100 workers. The new hg38 totals also match the earlier prototype exactly.

## Checks

- The [six-base tie case](reproduce-tie.sh) returned 598 candidates per filter on 0efdf0f and 200 on bd136a5. Each run retained the same 100 forward and 100 reverse hits as the CPU. The second binary used the committed fix with only counters added.
- All 11 CTest targets passed on the unmodified Release build, including 26 CUDA cases. The new test for the transition from exact to binned scores passed on uniform and biased backgrounds.
- Compute Sanitizer memcheck reported zero errors for both filters on 26 motifs spanning 1–128 bases, with mixed case, ambiguous bases and a 128 × 13 sequence matrix. Both filters matched the simple CPU scan for counts and thresholds at p = 0.25.
- Validation covered the 2,633 per-motif strand counts and thresholds. Individual hit coordinates were outside the scope of this count-only check.

## Reproduction

Use the [previous H100 workload and environment](README.md) with one H100 NVL, six allocated CPUs, three workers, one BLAS thread, `OMP_PROC_BIND=FALSE` and local `/tmp` storage. All three input SHA-256 digests matched [setup.sh](../setup.sh). Build bd136a5 for SM 90 with CUDA 12.9.1, CUTLASS 3.9.2, GCC 14.3 and oneMKL 2025.3.1. Enable `BLAMM_TEST_CUDA` for the tests. Keep the clean binary for the FP32 checks and apply only `counters.patch` to a separate copy for the two loss filters.

Run each case in a fresh directory using the corresponding binary. Set `mode` to `fp16` or `int8` for both references and to `auto` or `cublas` for chromosome 1. Set `ref` to `chr1` or `hg38` and use absolute paths for `binary` and `data`.

```bash
unset BLAMM_CUDA_FAST_COUNT
export BLAMM_CUDA_WORKERS=3 BLAMM_CUDA_BACKEND="$mode"
/usr/bin/time -f "%e %U %S %M" -o usage "$binary" scan -c -t 6 -rc -pt 1e-4 --count -o hits.tsv "$data/core.jaspar" "$data/$ref.fa"
```
