# H100 NVL low-precision count experiments

**Unsigned INT8 with Hopper warp-group MMA counted hg38 in 33.94 seconds.** This is 1.63× the throughput of the [existing three-worker branch FP16 result](../gpu-workers/README.md) and 1.16× that of a new FP16 kernel using the same loss formulation.

| Count path | hg38 wall (s) | Candidates returned | Excess over 1,780,568,938 hits |
|---|---:|---:|---:|
| Existing branch FP16 (earlier run) | 55.26 | — | — |
| FP16 loss, warp MMA | 39.42 | 1,806,484,529 | 1.45% |
| FP8 E4M3 inputs, converted to FP16 by compiler | 38.84 | 2,099,127,562 | 17.89% |
| Native FP8 E4M3, warp-group MMA | 37.64 | 2,099,127,562 | 17.89% |
| Unsigned INT8, warp MMA | 34.56 | 1,859,011,103 | 4.40% |
| Unsigned INT8, warp-group MMA | 33.94 | 1,859,011,103 | 4.40% |

Most of the observed gain over the existing FP16 implementation was already present with the custom FP16 kernel. Comparing warp MMA alone, unsigned INT8 provided 1.14× the throughput of custom FP16. Native FP8 caused about 240 million more host candidate checks than INT8. Wall times include background estimation, thresholds, input, device work, host checks and count output. Each whole-genome variant ran once. Small differences such as the 0.62 s between the two INT8 paths may reflect run variability.

## Workload

These count-only runs used all 2,633 non-redundant JASPAR CORE 2026 profiles, both strands and a nominal p-value of 0.0001 on the [published hg38 and chromosome 1 inputs](../README.md#workload). The H100 NVL host had six allocated AMD EPYC 9454P cores. The build used GCC 14.3, CUDA 12.9.1, driver 595.112.13, CUTLASS 3.9.2 and oneMKL 2025.3.1. All runs used local storage in `/tmp`, three scan workers, `-t 6`, single-threaded BLAS, `OMP_PROC_BIND=FALSE` and the fast theoretical count option. The 55.26 s baseline comes from the earlier GPU worker experiment.

## Design

For each oriented motif, scale the per-base losses from BLAMM's theoretical p-value table by its exclusion boundary. Use the larger of the exact and binned boundaries when both apply. A zero boundary cannot accept a window. Round nonnegative losses down, saturating at the rejection level. Unsigned INT8 uses a scale of 255 and INT32 accumulation. The other paths scale to 256 and accumulate in FP32. FP8 uses normal E4M3 levels with smaller values rounded to zero. FP16 first rounds down to a 1/512 grid. Every surviving candidate passes through the existing CPU boundary and theoretical acceptance checks.

The custom kernels pack one-hot DNA, keep candidate filtering in registers and specialize the short inner dimensions. Warp kernels use 32×32 output tiles. The native Hopper kernels use 64×64 tiles, staged sequence data and CUTLASS warp-group instructions. Disassembly confirmed IMMA for warp U8, E4M3 unpack plus HMMA for the first FP8 attempt, and QGMMA and IGMMA for the native SM 90a kernels. The scanner logs identify the original FP16 dispatch path. The trial name and `TRIAL` environment variable identify the experimental kernel.

| Trial in results.tsv | Candidate filter |
|---|---|
| `fp16`, `fp16warm` | Existing FP16 score kernel with candidate counters |
| `sm80`, `sm80warm` | Existing score kernel with a newer FP16 MMA instruction |
| `half` | Custom FP16 loss kernel |
| `e4m3`, `e4m3wg` | FP8 warp and warp-group kernels, respectively |
| `u8`, `u8wg` | Unsigned INT8 warp and warp-group kernels, respectively |

## Evidence and limits

All 14 runs in [results.tsv](results.tsv) produced byte-identical per-motif strand counts and threshold files compared with the corresponding earlier local H100 reference. All chromosome 1 runs counted 134,556,472 matches. The TSV includes GNU time measurements, output hashes and the number of GPU candidates when instrumented. Candidate totals include padded or invalid windows returned before host boundary checks. No aggregate-match comparison can establish coordinate equality or guarantee correctness on other inputs.

For the existing score filter, switching the CUTLASS FP16 MMA instruction from 16×8×8 to 16×8×16 alone gave no clear improvement on chromosome 1. Warm checks took 5.08 s and 5.10 s respectively. The initial runs took 8.14 and 10.10 s. Initial process times varied considerably, including 6.39 s on the native FP8 chromosome 1 run. All observations are retained. The whole-genome figures are more useful for comparison.

This prototype targets this experiment only. It assumes the default 3072×250 sequence matrix, the verified JASPAR 2026 collection, theoretical count mode, one H100 and the existing host acceptance code. It does not implement a general CLI backend. Before general use, validate edge cases including ties, sequence padding and other motif lengths, and check containment of individual hits on targeted inputs. No GFF3 speedup was measured.

## Replay

The [experimental kernels](kernels/) and [host changes](host.patch) are isolated from the default build. Run the [replay script](replay.sh) from the repository root on the same cluster. It requires the Git history through `faf85d5`, the [verified inputs](../setup.sh) and a CUTLASS v3.9.2 checkout. The data directory must contain `chr1.fa`, `hg38.fa` and `core.jaspar` without any saved dictionaries. Pass absolute paths or paths relative to this checkout.

```bash
bash benchmarks/h100-quantization/replay.sh /path/to/data /path/to/cutlass
```

The script builds the original worker branch in a fresh temporary directory, then relinks the experimental variants and verifies both output hashes for each trial against [the reference counts](../gpu-workers/results.tsv). It prints the temporary path so logs and output tables can be inspected. Timings exclude compilation and verification. The recorded runs used the same compiler flags with a pre-existing worker build. The packaged script was checked separately without repeating the timed series.
