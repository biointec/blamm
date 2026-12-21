# Reproducing the JASPAR CORE 2026 benchmarks

For the [three-GPU count comparison](../README.md#counting-matches-without-writing-individual-hits), see [Reproduce the GPU counts](#reproduce-the-gpu-counts). The [per-hit comparison](../README.md#end-to-end-scans-with-per-hit-output) uses BLAMM at [e62a09b](https://github.com/biointec/blamm/commit/e62a09b74c350a387bbdca10f10fb308571d1c1b) on the Intel and NVIDIA system and `c761727` on [Apple Silicon](#apple-silicon-per-hit-output). The [2018 collection results](2018.md) are archived separately. Changes in motif composition, software and output handling affect comparisons across the two experiments.

## Workload

We searched both strands with all 2,633 non-redundant [JASPAR CORE 2026](https://jaspar.elixir.no/downloads/) profiles at a nominal per-window p-value of 0.0001. This is the complete collection across taxa. Chromosome 1 is the first record of the [GATK hg38 reference](https://gatk.broadinstitute.org/hc/en-us/articles/360035890811-Resource-bundle). The whole reference includes all 3,366 records, including alternative contigs. The two inputs contain 230,481,012 and 3,043,453,468 A/C/G/T bases respectively. We retained ambiguous bases and allowed overlapping matches.

The per-hit comparison used two systems. The first ran Ubuntu 24.04 under WSL2 on an Intel Core i7-13700F with 16 cores and 24 logical CPUs, one GeForce RTX 4060 Ti (8 GB) and an SSD. The second ran macOS 27.2.1 on an 18-core Apple M5 Pro with 64 GiB of memory and an SSD. Each table entry measures a single invocation with warm or partially warm filesystem caches. Individual times can vary with CPU clocks, memory pressure and filesystem activity.

- Wall time covers process start through exit, measured with GNU time on Linux and Python's `time.perf_counter()` on macOS. It includes reading FASTA, estimating input composition, generating thresholds, scanning and writing uncompressed results to local storage. Downloads, input conversion, building the software, counting output rows and the final filesystem sync are outside the timer.
- The Intel and NVIDIA runs used oneMKL 2025.3 with a single BLAS thread per worker, CUDA 13.0 and CUTLASS 3.9.2. Each run used 24 CPU threads or the single GPU with the default host thread budget. The Mac used 18 CPU threads with Accelerate and NEON. Neither system used a saved dictionary or histograms.
- For single-process commands we report peak resident set size (RSS) from GNU time on Linux and `os.wait4` on macOS. For multiprocess commands we sample the sum of proportional set sizes (PSS) across the process tree once per second to avoid counting shared pages repeatedly. These estimates can miss short peaks. Both measures cover host memory only.
- Each tool emits one record per reported match. The records contain different fields and vary in size. The two library adapters include Python overhead and serialization. Multiple output shards are left separate. Sorting and concatenation are excluded.

## Memory and output

| Scanner | Chr 1 peak MiB | hg38 peak MiB | hg38 output GB | hg38 count-only peak MiB |
| --- | ---: | ---: | ---: | ---: |
| M5 Pro, Accelerate (128) | 105 | 134 | 135.78 | — |
| i7-13700F, oneMKL (128) | 287 | 301 | 135.78 | 255 |
| i7-13700F, oneMKL (48) | 252 | 262 | 135.78 | 250 |
| cuBLAS | 530 | 509 | 135.78 | 501 |
| Fused FP32 | 342 | 370 | 135.78 | 361 |
| Fused FP16 | 342 | 341 | 135.78 | 350 |
| MOODS | 2,063 | 2,816 | 158.38 | — |
| LightMotif | 534 | 548 | 90.31 | — |
| yamtk | 336 | 3,172 | 132.95 | — |
| FIMO | 58 | — | — | — |

Peak host memory uses sampled PSS for FIMO, MOODS and LightMotif and RSS for BLAMM and yamtk. GB uses decimal units. Each count table is 85,584 bytes. The [measurements](results.tsv) include elapsed, user and system time, memory, output size and match counts for each run, plus the two earlier CPU runs used for the tuning comparison. In the TSV, `fused` means fused FP32, `fp16` means fused FP16 with rescoring, and a dash marks a field that does not apply.

We counted output rows after each per-hit scan, excluding headers, then removed the per-hit files. On the Intel and NVIDIA system, the BLAMM threshold files agreed byte for byte for each reference. All hg38 BLAMM count tables agreed down to the individual motif and strand. This checks totals, leaving individual coordinates and scores unverified on the complete genome.

### Earlier count-only results

These [measurements](results.tsv) use the same revision (`e62a09b`) and desktop as the Intel and NVIDIA per-hit runs. The GPU runs used one scan worker, before the introduction of the FP16 and INT8 loss filters.

| BLAMM backend | hg38 count-only time | Speedup over default CPU in count-only mode |
| --- | ---: | ---: |
| CPU (oneMKL) | 1,139.31 s | 1.00× |
| cuBLAS | 729.79 s | 1.56× |
| Fused FP32 | 258.66 s | 4.40× |
| Fused FP16 | 175.43 s | 6.49× |

## How to interpret the comparison

The nominal p-value is the same across tools. The resulting score cutoffs and hit sets can differ. The measurements compare end-to-end workflows, including different amounts of output. They cannot establish accuracy or isolate GPU kernel performance.

BLAMM reads the JASPAR counts directly, adds 0.25 per nucleotide per column and uses the reference frequencies. The other workflows use the same smoothing and a strand-symmetric background derived from the same reference. FIMO averages complementary frequencies on two-strand scans. We round the shared background to multiples of 2⁻²³ for exact normalization in single precision. The other workflows receive the background during input preparation, giving them the benefit of excluding that pass from their timings.

| Scanner | Configuration and output |
| --- | --- |
| BLAMM | GFF3 with coordinates, motif, strand and raw score. Count-only runs use the same filtering and write per-motif strand counts. |
| [FIMO 5.5.9](https://meme-suite.org/meme/doc/fimo.html?man_type=cmd) | 24 concurrent processes scan disjoint motif sets. Streaming TSV with scores and p-values, omitting matched sequences and q-values. Streaming avoids truncation by the default score storage limit. |
| [yamtk 2.3.2](https://github.com/bjmt/yamtk/tree/d174551adaf2558a34cb18eb9e37eedab7f16e31) | Native 24-thread scan. TSV includes p-values, scores and matched sequence. |
| [LightMotif](https://github.com/althonos/lightmotif) | Python distribution 0.10.1. Explicit log-odds matrices, native MEME-style score thresholds and striped sequence scanning. |
| [MOODS](https://github.com/jhkorhonen/MOODS) | MOODS-python 1.9.4.1. Native threshold calculation and multi-motif scanner with a seven-base lookahead window. |

Some JASPAR motifs have different counts at each position. To avoid discarding motifs that yamtk rejects as raw counts, [prepare.py](prepare.py) converts each column independently to MEME probabilities for FIMO and yamtk. FIMO's extra pseudocount is disabled. yamtk requires a positive pseudocount, so we use one across a nominal billion sites to minimize the second smoothing step.

[The library adapters](libraries.py) share preprocessed matrices across 24 Linux worker processes. Each scans 262,144-base blocks with a right overlap of 32 bases. Workers report only starts in their own block, using zero-based, half-open intervals. They emit six TSV columns giving sequence, start, end, motif, score and strand. Non-ACGT symbols break matches. LightMotif requires conversion of other ambiguity codes to N. Both adapters calculate thresholds within the timed command.

## What changed on the CPU

We ran the same chromosome 1 GFF3 benchmark before and after the CPU optimization. Both runs at each height used the same compiler, oneMKL, 24 workers and all 2,633 motifs. Every scan reported 134,556,472 matches.

| CPU matrix height | [Before](https://github.com/biointec/blamm/commit/9c6998629303d7f5685aa8576880fd165fca403e) | [After](https://github.com/biointec/blamm/commit/e62a09b74c350a387bbdca10f10fb308571d1c1b) | Speedup |
| ---: | ---: | ---: | ---: |
| 128 (default) | 695.78 s | 85.27 s | 8.16× |
| 48 | 148.02 s | 86.64 s | 1.71× |

The longer motifs had little effect in a pilot on the first six million bases. With the earlier code at height 128, counting took 15.23 s with all motifs and 14.52 s after removing the two longest profiles (31 and 33 bp). Keeping all motifs and changing only the height to 48 reduced this to 3.69 s.

The larger collection increased the amount of score data that workers repeatedly wrote and read. With both strands, each worker produced 5,266 score columns. At height 128 the 24 score buffers alone occupied 61.7 MiB, twice the size of the 30 MiB shared L3 cache. BLAMM now processes one of the seven existing motif tiles at a time and reuses the buffer across offsets. The widest tile has 1,726 columns, so the buffers together occupy 20.2 MiB. On x86 with SSE, the scanner also checks 16 scores at once and skips the group if all fall below the cutoff.

Each matrix multiplication retains its original dimensions. We compared the sorted GFF3 output before and after the change on the six-million-base pilot. All 3,858,681 records matched byte for byte at each height. Changing the height can change the last digits of scores. The timings give little reason to change the CPU default on this machine.

### Apple Silicon per-hit output

The `cpu-accelerate` rows in [results.tsv](results.tsv) use Apple Clang 21, C++11 Release, Accelerate with its default threading policy, and a CPU matrix height of 128. We collected CPU time and peak RSS with `os.wait4` and converted macOS RSS from bytes to KiB. The Mac and Intel runs used different BLAMM revisions, compilers and BLAS libraries.

The M5 Pro took 695.44 s for hg38 and 46.01 s for chromosome 1. We tallied the GFF3 records by motif and strand. After matching the reference row order for motifs of equal length, the count tables matched the published SHA-256 checksums for [hg38](results.tsv) and [chromosome 1](a100-loss-filters/verification.tsv). The Mac threshold files differed from the Linux files even after reordering.

To repeat the Mac runs, build from the repository root and use a clean directory containing the three inputs verified by [setup.sh](setup.sh). Set `data` to that directory. The commands write uncompressed GFF3 and a separate threshold table for each reference.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=11 \
    -DBLA_VENDOR=Apple -DBLAMM_CUDA=OFF
cmake --build build --parallel
binary="$PWD/build/blamm"
cd "$data"
for ref in chr1 hg38; do
    "$binary" scan -t 18 -rc -pt 1e-4 -o "$ref.gff3" \
        --thresholds-output "$ref.thresholds.tsv" core.jaspar "$ref.fa"
done
```

### Apple Silicon counts

On an 18-core Apple M5 Pro, we counted both strands of chromosome 1 with all 2,633 JASPAR CORE 2026 motifs. The builds used macOS 27.2.1, Apple Clang 21, C++11 Release, Accelerate and the default CPU matrix height of 128. Each time covers one invocation, including input, threshold calculation and output.

| Revision | CPU scan | Wall time |
| --- | --- | ---: |
| `f0647fa` | Scalar candidate checks | 56.23 s |
| `3f8f785` | NEON candidate checks | 46.81 s |

Both runs returned 134,556,472 matches with byte-identical per-motif strand counts and threshold files. NEON reduced wall time by 17% by skipping groups of 16 scores below the cutoff.

To repeat the comparison, use the `chr1.fa` and `core.jaspar` files verified by [setup.sh](setup.sh). From a clean directory containing just those inputs, run each CPU binary with the same options.

```bash
blamm scan -t 18 -rc -pt 1e-4 --count -o counts.tsv --thresholds-output thresholds.tsv core.jaspar chr1.fa
```

### Smaller CPU workloads

On the first six million bases of chromosome 1, we timed three count-only runs per binary and workload, alternating the order of the two binaries. The table shows median wall time in seconds including process startup. All before-and-after count tables agreed within each configuration. The advantage was largest for the full collection at height 128. For eight motifs, both versions spent about the same time.

| Profiles | Height | oneMKL before | oneMKL after | OpenBLAS before | OpenBLAS after |
| --- | ---: | ---: | ---: | ---: | ---: |
| First 8 (2026) | 128 | 0.107 | 0.110 | 0.061 | 0.059 |
| First 64 (2026) | 128 | 0.199 | 0.179 | 0.163 | 0.134 |
| All 1,404 (2018) | 128 | 3.313 | 1.489 | 3.527 | 1.629 |
| All 2,633 (2026) | 128 | 15.394 | 2.375 | 16.111 | 2.608 |
| All 2,633 (2026) | 48 | 3.900 | 2.369 | 4.394 | 2.708 |

We used 24 workers with oneMKL 2025.3 or OpenBLAS 0.3.26. The [pilot commands](#cpu-pilot) show the input and settings.

## Why the hit counts differ

A short motif can have a best possible score whose probability already exceeds the requested threshold. Under the shared background for chromosome 1, 449 profiles have this property. We computed the probability of the maximum score by multiplying, across positions, the sum of background frequencies of all bases tied for the best weight.

In a separate check on the first 1,050,000 bases, we kept the background of the entire chromosome. [MOODS chooses a threshold just below the maximum](https://github.com/jhkorhonen/MOODS/blob/568b8fcfd781af14a505743206dd05923e6cc954/core/moods_tools.cpp#L208-L212) when the highest score bin alone exceeds the requested probability. This accounts for much of the difference on this sample.

| Workflow | All matches | Matches for those 449 motifs |
| --- | ---: | ---: |
| FIMO | 706,889 | 0 |
| yamtk | 708,087 | 0 |
| LightMotif | 740,449 | 19,890 |
| MOODS | 1,151,401 | 435,337 |

These figures describe the four workflows with a shared background. BLAMM estimates separate nucleotide frequencies and uses its own conservative treatment of score boundaries. We did not use this sample to adjust any timing or hit total.

## Reproduce

Use a fresh directory on Linux. Requirements include a C++ compiler, CMake, zlib development files, Python 3.12 with venv and development headers, GNU time, GNU coreutils, Git, curl and the [BLAMM build dependencies](../README.md#build). Set up oneMKL and CUDA in the shell first. Run the following in Bash from the repository root. The setup script downloads the reference and motif set, verifies SHA-256 checksums and builds the comparison software locally.

```bash
repo=$PWD
mkdir blamm-benchmark && cd blamm-benchmark
bash "$repo/benchmarks/setup.sh"
git clone --branch v3.9.2 --depth 1 https://github.com/NVIDIA/cutlass.git tools/cutlass
cmake -S "$repo" -B build -DCMAKE_BUILD_TYPE=Release \
    -DBLA_VENDOR=Intel10_64_dyn -DBLAMM_USE_MKL_BATCH=ON \
    -DBLAMM_CUDA=ON -DBLAMM_FUSED_CUDA=ON -DCUTLASS_ROOT="$PWD/tools/cutlass" \
    -DCMAKE_CUDA_ARCHITECTURES=89
cmake --build build --parallel
export PATH="$PWD/build:$PWD/bin:$PWD/tools/env/bin:$PATH"
python "$repo/benchmarks/prepare.py" data/chr1.fa data/hg38.fa
```

Select the CUDA architecture appropriate to your GPU. The following commands create a fresh directory for every run. The optional `--discard-hits` removes only the newly generated per-hit files after checking their line counts. Logs, threshold and count tables, and JSON measurements remain under `runs/`. Allow at least 200 GB of free space when running one whole-genome scan at a time with this option. Keeping all per-hit files requires considerably more space.

```bash
driver="$repo/benchmarks/run.py"
python "$driver" data/chr1.fa fp16 fused cublas cpu --discard-hits
python "$driver" data/chr1.fa cpu --height 48 --discard-hits
python "$driver" data/chr1.fa lightmotif moods yamtk fimo --discard-hits

for backend in fp16 fused cublas cpu; do
    opts=()
    if [ "$backend" = cpu ]; then opts=(--height 48); fi
    python "$driver" data/hg38.fa "$backend" "${opts[@]}" --discard-hits
    python "$driver" data/hg38.fa "$backend" "${opts[@]}" --count
done
python "$driver" data/hg38.fa cpu --discard-hits
python "$driver" data/hg38.fa cpu --count
python "$driver" data/hg38.fa lightmotif moods yamtk --discard-hits
```

To reproduce the hit-count diagnostic, keep the full chromosome 1 background and retain the output files in a separate directory.

```bash
(
    mkdir calibration && cd calibration
    head -n 10501 ../data/chr1.fa >chr1.fa
    cp ../data/chr1.{json,meme} ../data/chr1.*.meme .
    python "$driver" chr1.fa lightmotif moods yamtk fimo
    python "$repo/benchmarks/diagnose.py"
)
```

### CPU pilot

For the before-and-after check, build both `9c69986` and `e62a09b` in separate directories. Use the oneMKL build above or a second Release build with `-DBLA_VENDOR=OpenBLAS -DBLAMM_CUDA=OFF -DCMAKE_CXX_STANDARD=11`. Each command below assumes the selected `blamm` comes first on `PATH`. The [2018 benchmark](2018.md) includes the URL for the older collection.

```bash
mkdir pilot && cd pilot
{
    echo '>chr1'
    sed -n '2,60001p;60001q' ../data/chr1.fa | tr -d '\n' | tr 'a-z' 'A-Z' | fold -w 50
    echo
} >pilot.fa
head -n 40 ../data/core.jaspar >first8.jaspar
head -n 320 ../data/core.jaspar >first64.jaspar
export MKL_THREADING_LAYER=GNU OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo 'MATRIX_S_H_CPU 128' >settings.cfg
/usr/bin/time -f '%e s' blamm scan --count -rc -pt 1e-4 -t 24 -o hits.tsv ../data/core.jaspar pilot.fa
```

Substitute the desired motif file and height. For the per-hit check, omit `--count`, use a GFF3 output name and compare files after sorting with `LC_ALL=C sort` to account for worker scheduling.

## Reproduce the GPU counts

The [count-only comparison](../README.md#counting-matches-without-writing-individual-hits) uses the FP16 score filter at `25ef908` as the baseline for each GPU. Both loss filters use `bd136a5`. Each command requests three workers and six CPU threads on one visible GPU. GNU time measures the whole process, including input and count output.

| GPU | CUDA target | Measurements |
| --- | ---: | --- |
| GeForce RTX 4060 Ti | 89 | [Baseline and loss filters](rtx4060ti-loss-filters.tsv) on the desktop described [above](#workload) |
| A100 SXM4 | 80 | [Baseline](a100-loss-filters/results.tsv) and [loss filters](a100-loss-filters/verification.tsv). Average the two `src` runs for each loss filter. |
| H100 NVL | 90 | [Baseline](h100-loss-filters/README.md) and [loss filters](h100-loss-filters/verification.tsv). The timed builds included [candidate counters](h100-loss-filters/counters.patch). |

Use Bash from a clone containing both revisions. Load oneMKL and CUDA, set `CUTLASS_ROOT` to an absolute path to CUTLASS 3.9.2, and put `core.jaspar` and `hg38.fa` in a clean data directory without saved dictionaries. The last section of [setup.sh](setup.sh) gives the download URLs and SHA-256 checksums. Set `data` and `arch` below for your system.

The commands build uninstrumented binaries. For the H100 counter runs, see the [verification report](h100-loss-filters/verification.md#reproduction).

```bash
set -eo pipefail
data=/path/to/data
arch=89
work=$(mktemp -d)
echo "Results in $work"
export OMP_PROC_BIND=FALSE OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1
export BLAMM_CUDA_WORKERS=3 BLAMM_CUDA_FAST_COUNT=1

for rev in 25ef908 bd136a5; do
    mkdir "$work/$rev"
    git archive "$rev" | tar -xf - -C "$work/$rev"
    cmake -S "$work/$rev" -B "$work/$rev/build" -DCMAKE_BUILD_TYPE=Release \
        -DBLA_VENDOR=Intel10_64_dyn -DBLAMM_USE_MKL_BATCH=ON \
        -DBLAMM_CUDA=ON -DBLAMM_FUSED_CUDA=ON -DCUTLASS_ROOT="$CUTLASS_ROOT" \
        -DCMAKE_CUDA_ARCHITECTURES="$arch"
    cmake --build "$work/$rev/build" --target blamm --parallel 6
done

run_counts() (
    dir="$work/$1-$2"
    mkdir "$dir" && cd "$dir"
    export BLAMM_CUDA_BACKEND="$2"
    /usr/bin/time -f '%e %U %S %M' -o usage \
        "$work/$1/build/blamm" scan -c -t 6 -rc -pt 1e-4 --count -o hits.tsv \
        "$data/core.jaspar" "$data/hg38.fa" >log 2>&1
    echo "$1 $2"
    cat usage
    sha256sum hits.tsv PWMthresholds.txt
    cmp hits.tsv "$work/25ef908-fp16/hits.tsv"
    cmp PWMthresholds.txt "$work/25ef908-fp16/PWMthresholds.txt"
)

run_counts 25ef908 fp16
run_counts bd136a5 fp16
run_counts bd136a5 int8
```

The expected total is 1,780,568,938 matches. The two `cmp` checks verify the complete per-motif strand counts and thresholds against the baseline. They do not compare individual hit coordinates.
