# A100 verification of GPU loss filters

This report covers 0efdf0f. See the [A100 verification](verification.md) and [H100 verification](../h100-loss-filters/verification.md) of the cutoff fix in bd136a5.

On a single A100-SXM4-80GB, the FP16 loss filter reduced full hg38 wall time by **27.3%** versus master. Unsigned INT8 was the fastest path at **42.21 s**. Both FP32 paths stayed within 1% of master on both references. All counts and threshold files matched. The remaining performance issue is extra CPU validation at cutoff ties.

## End-to-end counts

Times are seconds per invocation, including input, threshold preparation and output. Cells with two runs show the arithmetic mean rounded to hundredths. All other cells have one run. See [individual measurements and SHA-256 digests](results.tsv) for repetition numbers, CPU times and memory samples. GPU samples were taken every three seconds, so short runs can miss peak usage.

| GPU path | chr1 master 25ef908 | chr1 branch 0efdf0f | hg38 master 25ef908 | hg38 branch 0efdf0f |
|---|---:|---:|---:|---:|
| Fused FP32 | 11.84 | 11.85 | 141.07 | 141.13 |
| cuBLAS FP32 | 21.17 | 21.01 | 261.09 | 259.92 |
| FP16 | 6.22 | 4.50 | 66.69 | 48.46 |
| Unsigned INT8 | unavailable | 4.02 | unavailable | 42.21 |

We ran chr1 twice except cuBLAS. On hg38 we repeated the branch FP16 and INT8 measurements. The default GPU path remains fused FP32 on this device. Both loss filters require eligible theoretical counts. There is no FP8 backend on this branch.

The [H100 measurements](../h100-loss-filters/README.md) used the same scanner revision and workload. All 23 A100 runs, including two earlier prototype controls, agreed with the H100 count and threshold hashes. The per-motif strand tables contain 134,556,472 hits on chr1 and 1,780,568,938 on hg38. These comparisons cover counts. Coordinate comparisons used small synthetic inputs only.

## Excess candidates at the cutoff

The branch took 4.1% longer for FP16 and 6.0% longer for INT8 than the earlier [SM 80 prototype](https://github.com/biointec/blamm/tree/cee858ee6dcede1a3a09df752cc39948ecf4bccd/benchmarks/a100-quantization) rerun on this node (46.54 s and 39.81 s). The prototype is a different baseline from master. A candidate is a packed index sent to the CPU before exact validation and can include padding. See [counter measurements](candidates.tsv) for separate instrumented runs.

| Reference | Filter | Branch candidates | Diagnostic candidates | Extra indices on branch |
|---|---|---:|---:|---:|
| chr1 | FP16 | 148,163,673 | 136,494,655 | 11,669,018 |
| chr1 | INT8 | 152,296,799 | 140,592,487 | 11,704,312 |
| hg38 | FP16 | 1,960,016,788 | 1,806,484,529 | 153,532,259 |
| hg38 | INT8 | 2,012,735,707 | 1,859,011,103 | 153,724,604 |

The two chr1 rows reproduce the H100 observations exactly. On hg38, direct counters also agreed with independent Nsight Systems profiles of the unmodified scanner. Each trace contained 7,926 host-bound arrays larger than four bytes. Dividing their combined size by four gives the branch total above. The other 7,927 transfers were four-byte scalars. This check depends on the transfer sizes in these traces.

In [PvalueTable::normalizedLosses](../../src/pvalue.cpp#L227-L240), the upper bound is rounded outward. An individual loss at the excluded boundary can then normalize just below one and pass the GPU filter. The CPU rejects it. A diagnostic build saturated individual losses rejected by `accepts(value)` and kept conservative rounding elsewhere. All contributions are nonnegative, so adding more loss cannot rescue a rejected contribution.

The diagnostic recovered the prototype candidate totals on hg38 and produced identical counts and thresholds on both references. It also passed the CUDA loss, tie/fallback and multiple-worker test cases. The [six-base reproducer](../h100-loss-filters/reproduce-tie.sh) yielded 598 candidates per filter on the branch and 200 with the diagnostic, with the same 200 CPU-confirmed hits. The normalization change remains experimental.

On hg38 the counter-only build took 48.59 s for FP16 and 43.25 s for INT8. With the same counters and only the saturation decision changed, times fell to 46.50 s and 39.91 s. User CPU time fell from 109.46 to 100.07 s and from 98.94 to 89.30 s, respectively. These are single measurements in separate processes. The exact candidate differences are reproducible, but timing differences may vary. The next step is to check normalization across more backgrounds and excluded-bin boundaries before adopting the change.

## Build and verification

Both clean Release builds completed without compiler errors or warnings using GCC 14.3, CUDA 12.9.1, CUTLASS 3.9.2, CMake 3.31.8 and oneMKL 2025.3.1. The failed CMake BLAS API probe checked for an OpenBLAS threading symbol. The subsequent oneMKL checks succeeded. An initial shell wrapper resolved `source env` to the system executable. Using `source ./env` fixed the wrapper before configuration.

All 11 CTest suites passed on the branch, including 25 CUDA cases. Compute Sanitizer memcheck reported zero errors for either filter on small synthetic inputs. Additional comparisons with simple CPU scans covered motifs from 1 to 128 bases, two groups, ambiguous and mixed-case sequences, padding and two p-values. FP16 and fused FP32 GFF3 record multisets matched master. FP16 fell back to the score path for height 129, a 129-base motif or disabled fast counting. Explicit INT8 requests for those settings and for GFF3 failed as expected and preserved existing output.

## Replay on SM 80

Use a clean checkout of 0efdf0f with one visible GPU, oneMKL and CUTLASS installed. Set `CUTLASS_ROOT` and `data` to absolute paths. Both strands of the 2,633 JASPAR CORE 2026 profiles were scanned. The three input files matched the SHA-256 values in [setup.sh](../setup.sh). The node had 12 allocated AMD EPYC 7413 cores. Each timed scan requested six threads and used three GPU workers. Files were on local storage under `/tmp`. Run each invocation in a fresh directory.

```bash
set -eo pipefail
export OMP_PROC_BIND=FALSE OPENBLAS_NUM_THREADS=1 MKL_THREADING_LAYER=GNU
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset BLAMM_CUDA_WORKERS BLAMM_CUDA_FAST_COUNT BLAMM_CUDA_BACKEND
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBLA_VENDOR=Intel10_64_dyn \
    -DBLAMM_USE_MKL_BATCH=ON -DBLAMM_CUDA=ON -DBLAMM_FUSED_CUDA=ON \
    -DCUTLASS_ROOT="$CUTLASS_ROOT" -DCMAKE_CUDA_ARCHITECTURES=80 -DBLAMM_TEST_CUDA=ON
cmake --build build --parallel 8
ctest --test-dir build --output-on-failure
binary="$PWD/build/blamm"
export BLAMM_CUDA_WORKERS=3
for ref in chr1 hg38; do
    for mode in fused cublas fp16 int8; do
        run=$(mktemp -d "/tmp/blamm-$ref-$mode.XXXXXX")
        echo "$run"
        (
            cd "$run"
            export BLAMM_CUDA_BACKEND="$mode"
            /usr/bin/time -o usage -f '%e %U %S %M' "$binary" scan -c -t 6 -rc -pt 1e-4 \
                --count -o hits.tsv "$data/core.jaspar" "$data/$ref.fa" >log 2>&1
            sha256sum hits.tsv PWMthresholds.txt
        )
    done
done
```

For master use 25ef908 and omit INT8. For the diagnostic, follow the [H100 reproducer](../h100-loss-filters/README.md#reproduce-the-tie-case) with architecture 80. The counter and normalization patches there implement the same measurements. Repeat the loop for both binaries with `fp16` and `int8` and sum the three worker values printed as `CANDIDATES` in each log.
