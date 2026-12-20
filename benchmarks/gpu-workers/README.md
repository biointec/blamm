# GPU workers and theoretical counts

See also the [A100 FP16 and INT8 kernel experiments](../a100-quantization/README.md) using the three-worker configuration.

Three host workers per GPU overlap CPU processing of candidate matches with device work on other sequence blocks. In the JASPAR CORE 2026 whole-genome benchmark, this overlap accounts for most of the speedup. A separate count optimization skips work whose results would be discarded.

## Whole-genome count results

| GPU | Precision | Stock (s) | Prototype (s) | Stock / prototype |
|---|---|---:|---:|---:|
| A100 SXM4 80 GB | FP16 | 179.10 | 66.89 | 2.68× |
| A100 SXM4 80 GB | FP32 | 242.40 | 140.59 | 1.72× |
| H100 NVL | FP16 | 139.12 | 55.52 | 2.51× |
| H100 NVL | FP32 | 200.44 | 118.13 | 1.70× |

One invocation per whole-genome configuration. These timings include composition estimation, threshold construction, scanning and count output. Each run counted 1,780,568,938 matches. The per-motif strand counts and thresholds matched byte for byte across both precisions and both systems.

[Individual measurements](results.tsv) use three source labels. `stock` is the published revision e62a09b. `probe` is that revision with worker concurrency, the optional shortcut and phase timers. `branch` identifies verification runs with the implementation based on 3b8df27. It uses validated, BLAMM-specific options and one future per worker to propagate errors. It omits the prototype's phase timers. Repeated rows represent separate invocations.

### Branch verification

| GPU | Input | FP16 (s) | Fused FP32 (s) | Matches |
|---|---|---:|---:|---:|
| A100 SXM4 80 GB | Chromosome 1 | 6.14 | 11.72 | 134,556,472 |
| A100 SXM4 80 GB | hg38 | 66.61 | 140.59 | 1,780,568,938 |
| H100 NVL | Chromosome 1 | 5.15 | 9.76 | 134,556,472 |
| H100 NVL | hg38 | 55.26 | 118.54 | 1,780,568,938 |

Each row shows one run per precision with three workers and the count shortcut. All count tables and threshold files matched the corresponding reference byte for byte.

On the H100, commit `98ccc08` counted hg38 2.52× faster with FP16 and 1.69× faster with fused FP32 than the respective stock runs above. FP16 was 2.15× as fast as fused FP32. The H100 verification used `-t 6` and local storage in `/tmp`. The TSV also records chromosome 1 runs with each optimization enabled separately.

## What changed

One worker takes a block from the synchronized FASTA reader, submits GPU work, copies candidates back and checks them on the CPU. With only one worker, the GPU sits idle during those CPU checks. In a stock A100 Nsight Systems trace of chromosome 1 FP16 counting, kernels took 4.12 s, transfers took 0.044 s, and gaps between result copies and the next counter reset took 8.29 s. A separate CPU timer attributed 8.43 s to candidate extraction. Time inside a blocking CUDA copy includes waiting for kernels.

The extra workers use the same CUDA kernels, with independent buffers and counts. In theoretical count mode the final decision is the p-value table's loss comparison. The shortcut keeps the sequence boundary check and that comparison. It skips coordinate lookup, score reconstruction and tie rescoring. Empirical thresholds, other cutoffs and per-hit output retain the ordinary processing path.

| Chromosome 1 FP16 count configuration | A100 (s) | H100 (s) |
|---|---:|---:|
| One worker, ordinary | 16.78, 14.87 | 15.45 |
| One worker, shortcut | 10.41, 10.37 | 8.92 |
| Three workers, ordinary | 6.56 | 5.46 |
| Three workers, shortcut | 6.08, 6.05 | 5.15 |

A100 sampling showed mean whole-process GPU busy time rising from about 30% to 73% for FP16 and 49% to 86% for FP32. These coarse snapshots include startup. Three workers used about 1,021 MiB and 1,415 MiB of GPU memory respectively in the sampled runs. Buffer sizes depend on matrix dimensions and the motif collection.

GFF output has different limits. Stock A100 FP16 took 261.81 s to write 135.78 GB locally and 200.94 s to format the records and send them to /dev/null. The latter runs are tagged `gff-null` and only the reported totals and thresholds were checked. Real GFF runs also passed row-count and byte-size checks. No full-genome multi-worker GFF speedup was measured.

## Reproduce on this branch

Use the [published workload and input checksums](../README.md) with one visible GPU, default matrix dimensions and fresh working directories without dictionaries or histograms. Build this checkout in Release mode with oneMKL, CUDA and CUTLASS 3.9.2 as in the main benchmark, setting CMAKE_CUDA_ARCHITECTURES to 80 for A100 or 90 for H100. Both hosts used GCC 14.3, CUDA 12.9.1, driver 595.112.13 and oneMKL 2025.3.1. The A100 host had 12 allocated AMD EPYC 7413 cores and used BLAMM's default thread setting. The H100 host had six EPYC 9454P cores and used `-t 6`. Inputs and outputs were on local storage. Caches were warm or partially warm.

From the benchmark working directory containing build/blamm and data/, run in Bash with the build environment loaded.

```bash
set -e
root=$PWD
threads=(-t 6)  # H100 with six CPU cores. Use threads=() for the A100 run.
out=$(mktemp -d)
echo "$out"
export OMP_PROC_BIND=FALSE OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1
for ref in chr1 hg38; do
    for mode in fp16 fused; do
        for options in 1:0 3:1; do
            (
                export BLAMM_CUDA_BACKEND=$mode
                export BLAMM_CUDA_WORKERS=${options%:*}
                export BLAMM_CUDA_FAST_COUNT=${options#*:}
                mkdir "$out/$ref-$mode-$options"
                cd "$out/$ref-$mode-$options"
                /usr/bin/time -f '%e %U %S %M' -o usage \
                    "$root/build/blamm" scan "${threads[@]}" -c -rc -pt 1e-4 --count -o hits.tsv \
                    "$root/data/core.jaspar" "$root/data/$ref.fa" >log 2>&1
                grep -E 'GPU 0:|scan worker|Counted' log
                cat usage
                for file in hits.tsv PWMthresholds.txt; do
                    cmp "$file" "$out/$ref-fp16-1:0/$file"
                done
            )
        done
    done
done
```

Add `1:1` and `3:0` to the options loop to isolate the changes. The worker count must be positive and fit the per-device host thread budget, which is at least one. Scan workers and GFF writers share this budget. Each scan worker can use up to four spare threads for output and writes its own output when none are available. Limit concurrency on memory-constrained systems. The default is one scan worker per GPU. Fast counting is automatic for theoretical p-value thresholds in GPU count mode. Set `BLAMM_CUDA_FAST_COUNT=0` to disable it or `1` to enable it explicitly. The benchmark loop sets both options explicitly so the same commands work with the earlier opt-in implementation. The original prototype used different environment variables.

On the test cluster, inherited OMP_PROC_BIND=TRUE with GNU-threaded oneMKL narrowed the parent thread's affinity to a single CPU during MKL initialization. Native workers inherited that mask. Disabling binding for the benchmark subprocess preserved the scheduler allocation. Check actual thread affinity when comparing hosts.
