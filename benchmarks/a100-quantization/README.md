# A100 results for bench/h100-quantization

The custom FP16 loss kernel took **46.78 seconds** on average for hg38, saving **about 20 seconds** per invocation compared with the existing three-worker FP16 filter. That is **1.43× the throughput** or **30.0% less wall time**. The corresponding H100 NVL numbers in the branch were 55.26 s and 39.42 s, a 1.40× speedup. The A100 benefit is reproducible in both orders.

| Whole-genome counts on A100 | First (s) | Second (s) | Mean (s) | Speedup | Candidates |
|---|---:|---:|---:|---:|---:|
| Existing FP16 score kernel | 66.90 | 66.70 | 66.80 | 1.00× | 1,802,315,006 |
| FP16 score kernel with SM 80 MMA | 66.35 | 66.26 | 66.31 | 1.01× | 1,802,315,006 |
| Custom FP16 loss kernel | 46.79 | 46.76 | 46.78 | 1.43× | 1,806,484,529 |
| Unsigned INT8 loss kernel | 39.58 | — | 39.58 | 1.69× | 1,859,011,103 |

Changing CUTLASS instruction shape alone reduced elapsed time by 0.7%. Two trials are insufficient to establish a reliable small improvement. The custom FP16 path was about 20 seconds faster despite returning 4,169,523 more candidates than the baseline. Its gain cannot be attributed to fewer CPU candidates on this reference. This comparison does not isolate the contributions of packing, tile shape and loss scoring.

The warmed chromosome 1 baseline took 6.22 s. The first invocation took 12.28 s and is retained in the [full results](results.tsv). The FP16 loss kernel took 4.50 and 4.34 s. Candidate totals include padded positions before host validation.

All 15 runs matched the original per-motif strand counts and thresholds byte for byte. There were 1,780,568,938 matches for hg38 and 134,556,472 for chromosome 1. The A100 and H100 candidate totals agree for every corresponding trial that recorded them. The INT8 whole-genome time is a single observation. Native FP8 and Hopper warp-group instructions were unavailable.

**Recommendation.** Prioritize the custom FP16 loss path for theoretical counts. Keep the existing backend for unsupported shapes and output modes until separately tested. This experimental path requires the specified inputs and matrix settings. No GFF throughput or coordinate-level equivalence was tested.

See [methods and replay](METHOD.md), [individual measurements](results.tsv), [H100 measurements](hopper.tsv) and the [A100 replay script](replay-a100.sh). The default checkout does not activate the experimental path.
