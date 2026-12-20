# A100 validation of the cutoff fix in bd136a5

**The cutoff fix removed the excess candidates on both references.** Full hg38 wall time fell by 4.0% for FP16 and 5.0% for unsigned INT8 compared with 0efdf0f. The two FP32 paths stayed within 1% on both inputs.

All 16 runs produced the same per-motif strand counts and threshold files as the earlier A100 runs. Totals were 134,556,472 hits on chr1 and 1,780,568,938 on hg38. The hashes and all four measured candidate totals also agree with the [H100 verification](../h100-loss-filters/verification.md). The H100 loss-filter timings include candidate counters. The A100 timing table uses the uninstrumented binary.

## End-to-end count timings

| GPU path | chr1 before (s) | chr1 updated (s) | hg38 before (s) | hg38 updated (s) | hg38 time change |
|---|---:|---:|---:|---:|---:|
| FP16 | 4.50 | 4.35 | 48.46 | 46.50 | -4.0% |
| Unsigned INT8 | 4.02 | 3.90 | 42.21 | 40.11 | -5.0% |
| Fused FP32 | 11.85 | 11.88 | 141.13 | 140.80 | -0.2% |
| cuBLAS FP32 | 21.01 | 21.13 | 259.92 | 261.10 | +0.5% |

Before refers to 0efdf0f. Updated refers to bd136a5. The [individual measurements](verification.tsv) include two unmodified runs per loss filter and one per FP32 path on each reference. Means exclude the separate counter builds. Percentages use unrounded means. Small differences in single runs can reflect ordinary timing variability.

On hg38, mean user CPU time fell from 108.57 s to 100.15 s for FP16 and from 96.33 s to 89.50 s for INT8. This is consistent with the reduction in CPU validation work.

## Candidate counts

The updated filters returned exactly the [previous diagnostic totals](candidates.tsv) on both inputs. These are indices sent to the CPU for validation. They can include padding and need not equal accepted hits.

| Reference | Filter | Before | Updated | Fewer candidates |
|---|---|---:|---:|---:|
| chr1 | FP16 | 148,163,673 | 136,494,655 | 11,669,018 |
| chr1 | INT8 | 152,296,799 | 140,592,487 | 11,704,312 |
| hg38 | FP16 | 1,960,016,788 | 1,806,484,529 | 153,532,259 |
| hg38 | INT8 | 2,012,735,707 | 1,859,011,103 | 153,724,604 |

The earlier [A100 measurements](README.md) at 0efdf0f identified extra candidates at the loss cutoff. Commit bd136a5 uses the CPU acceptance predicate when normalizing each individual loss. This also handles the binned extension of the exact tail. Accepted contributions still round conservatively. The [six-base case](../h100-loss-filters/reproduce-tie.sh) now returns 200 candidates for 200 hits on each filter, down from 598. The CPU and GPU outputs agree.

## Setup

This run used the [original A100 protocol](README.md#replay-on-sm-80) with a fresh Release build of bd136a5 for SM 80. The same A100-SXM4-80GB and 12 allocated CPU cores were used with three GPU workers, six requested threads, one BLAS thread, `OMP_PROC_BIND=FALSE` and local `/tmp` storage. All three input SHA-256 digests matched [setup.sh](../setup.sh). Each invocation scanned 2,633 JASPAR CORE 2026 profiles with `scan -c -t 6 -rc -pt 1e-4 --count` and included input, thresholds and output in elapsed time.

A clean build with GCC 14.3, CUDA 12.9.1, CUTLASS 3.9.2, CMake 3.31.8 and oneMKL 2025.3.1 produced no compiler errors or warnings. The OpenBLAS symbol probe failed as expected with oneMKL. CMake selected oneMKL successfully.

To reproduce these totals, apply only [counters.patch](../h100-loss-filters/counters.patch) in a temporary copy of bd136a5, rebuild and sum the three worker values printed as `CANDIDATES` per invocation. The fix is already in this revision. For the six-base test pass the counter builds of 0efdf0f and bd136a5, in that order, to `reproduce-tie.sh`. The script labels the second binary `diagnostic`.

## Correctness checks

- All 11 CTest suites passed, including 11 CUDA threshold cases and 15 CUDA backend cases. The new exact-to-binned boundary test ran on the A100.
- An additional scan used the new test's ranked motif and all 262,144 nine-base words in lexicographic order, separated by N. A second group appended N and 1,048,576 lowercase g bases. At p-values 0.24999, 0.25, 0.2501 and 0.5 both loss filters matched the simple CPU scan for counts and thresholds on both strands. The uniform group produced 65,533, 65,536, 65,560 and 130,552 forward hits respectively.
- Compute Sanitizer memcheck reported zero errors for both filters on 17 synthetic motifs spanning 1–128 bases. All four GPU paths matched the simple CPU counts and thresholds on mixed-case inputs with ambiguous bases at p-values 0.0001 and 0.995.
- FP16 fell back to the score path for height 129, a 129-base motif and disabled fast counting. INT8 rejected these settings and GFF3 output while preserving existing files. FP16 and fused FP32 GFF3 records matched master on the synthetic sample after ignoring order. Full-genome checks covered counts and thresholds only.
