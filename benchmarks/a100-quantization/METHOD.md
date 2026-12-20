# A100 replay of the H100 count experiments

## Source and build

The quantization branch at a7af7d95ce29a35800213fa95c6511a14017be92 contains benchmark-only code under benchmarks/h100-quantization. A regular CMake build uses the same scanner as faf85d5. This run followed the branch replay by exporting faf85d5, building its unmodified sources, applying host.patch and relinking the trial objects. The source checkout was left intact.

The A100-SXM4-80GB used an AMD EPYC 7413 host, CUDA 12.9.1, NVIDIA driver 595.112.13, GCC 14.3.0, CMake 3.31.8, CUTLASS 3.9.2 and oneMKL 2025.3.1. All device objects were compiled for SM 80. The Release build used the same fused CUDA and batched oneMKL flags as the H100 experiments. Three scan workers processed separate blocks on one GPU with fast theoretical counts, one BLAS thread, OMP_PROC_BIND=FALSE and BLAMM -t 6. The scheduler allowed 12 physical cores on this node. The H100 used six allocated cores. Times are end-to-end comparisons of the two systems.

The original q-v2.cu translation unit instantiated an unsupported FP8 instruction even when selecting FP16 at runtime. The assembler reported that FP8 MMA requires target SM 89 or higher. In a temporary copy, ampere.patch replaces only the three FP8 launches with a not-supported error. The independent manual CUTLASS compilation emitted constexpr host/device warnings 20013 and 20015 in conv3d_problem_size.h and completed. The Hopper-only SM 90a kernels were excluded.

## Trial names

- **fp16** uses the original CUTLASS score filter with candidate counters.
- **sm80** changes the CUTLASS FP16 MMA instruction shape from 16×8×8 to 16×8×16 using the branch's sm80.patch. This replay links the same candidate counters into both score paths.
- **half** uses the branch's custom FP16 loss filter with FP32 accumulation. It packs one-hot DNA, uses normalized loss weights rounded down, filters in registers and validates candidates using the original CPU loss table. The timing measures these changes together.
- **u8** uses the unsigned INT8 loss filter with INT32 accumulation. Both loss filters come from q-v2.cu. The H100 replay used q-v1.cu for U8 and q-v2.cu for half. The corresponding warp U8 candidate totals are compared explicitly. The H100 comparison uses warp MMA, excluding native Hopper warp-group results.

The scanner log identifies all four runs as fused FP16 because the experiment branches after normal backend selection. TRIAL selects the experimental path. Disassembly of the qbench executable showed HMMA.1688.F32, HMMA.16816.F32 and IMMA.16832.U8.U8. The sm80counts executable contained the longer HMMA shape and the U8 instructions without the older HMMA shape.

## Timing and checks

The reference is the published JASPAR CORE 2026 workload with 2,633 non-redundant profiles, both strands and p-value 0.0001. The default 3072×250 sequence matrix, default thresholds and local /tmp storage were used. All three input SHA-256 hashes were checked. Each GNU time measurement covers a separate process from startup through count output, including composition and threshold preparation. Compilation, monitoring setup and validation are outside this timing. No saved histograms or dictionaries were used.

Each trial directory contains log, usage, hits.tsv, PWMthresholds.txt and a validation marker. For each run, both output files were compared against the A100 worker-branch files and their SHA-256 hashes checked against the H100 branch table. The summary checks the number of workers, hit totals and H100 candidate totals where available. Counts and thresholds establish equivalence for these outputs only. They do not prove coordinate equality, performance on other motif sets or a speedup for per-hit output.

Run order, UTC starts and timings are in trials.log. The first chromosome 1 baseline is included even though its startup was unusually slow. The primary comparison uses the whole-genome trials in opposite orders to limit ordering bias. The repository records the [trial log](trials.log) and [per-run measurements](results.tsv). The large per-run outputs and local system logs are excluded.

## Replay

The [H100 measurements](hopper.tsv) come from [the quantization branch at a7af7d9](https://github.com/biointec/blamm/tree/a7af7d95ce29a35800213fa95c6511a14017be92/benchmarks/h100-quantization). The [worker reference table](../gpu-workers/results.tsv) supplies the expected hashes. Fetch `bench/h100-quantization` from origin if your clone lacks the pinned commit.

The supplied script combines the build and execution commands, including the Ampere change. On this cluster run from this results directory with a BLAMM clone containing commits a7af7d9 and faf85d5, the three input files in a clean data directory, and a CUTLASS v3.9.2 checkout.

```bash
bash replay-a100.sh /path/to/blamm /path/to/data /path/to/cutlass
```

The script uses H100 reference hashes so it does not depend on a pre-existing A100 run. It creates a new temporary directory and prints the path. Copy the results before the job ends. The packaged script was syntax-checked, the referenced commits were verified and the patch was reapplied to verify identical source. The measurements used the same commands in separate build and trial scripts. The packaged replay has not been run a second time end to end.
