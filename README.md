# BLAMM — BLAS Accelerated Motif Matching

[![CPU tests](https://github.com/biointec/blamm/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/biointec/blamm/actions/workflows/ci.yml)

BLAMM finds position weight matrix (PWM) matches in DNA sequences. It scans on CPUs using BLAS, or on NVIDIA GPUs using cuBLAS or optional fused FP32, FP16 and INT8 kernels.

BLAMM scanned the human genome for 2,633 JASPAR CORE 2026 motifs and counted **1,780,568,938 matches in 36.09 seconds** using INT8 on a single GeForce RTX 4060 Ti. See the [GPU count benchmarks](#counting-matches-without-writing-individual-hits) or [compare per-hit scans](#end-to-end-scans-with-per-hit-output) with FIMO, MOODS, LightMotif and yamtk.

**Upgrading from 1.x?** BLAMM 2.0.0 writes GFF3 by default and replaces `MATRIX_S_H` with separate CPU and GPU settings. See the [migration notes](CHANGELOG.md#breaking-changes) before updating existing workflows.

## Build

You need CMake 3.22 or newer, a C++11 compiler, zlib 1.2.9 or newer, and a BLAS library with 32-bit integer interfaces. [OpenBLAS](https://www.openblas.net/) and [Intel oneMKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl.html) are suitable choices. GPU support also requires a CUDA toolkit and a compatible NVIDIA driver.

For example, on Ubuntu or Debian:

```bash
sudo apt install build-essential cmake libopenblas-dev zlib1g-dev
```

Build from the repository root:

```bash
cmake -S . -B build
cmake --build build --parallel
```

The executable is `build/blamm`. Builds default to Release, and CUDA support is detected automatically. To install into a chosen prefix:

```bash
cmake --install build --prefix "$HOME/.local"
```

Common build options:

| Option | Purpose |
| --- | --- |
| `-DBLAMM_CUDA=OFF` | Build for CPUs only |
| `-DBLAMM_CUDA=ON` | Require CUDA support |
| `-DBLA_VENDOR=OpenBLAS` | Select OpenBLAS explicitly |
| `-DBLA_VENDOR=Intel10_64lp` | Select the LP64 oneMKL interface |
| `-DBLAMM_USE_MKL_BATCH=ON` | Use oneMKL's batched GEMM API; requires its headers and libraries |
| `-DCMAKE_BUILD_TYPE=Debug` | Build with debugging information and assertions |

Use a separate build directory when changing compilers or CUDA toolkits.

To run the CPU tests, install Python 3.8 or newer before configuring the build, then run `ctest --test-dir build --output-on-failure --no-tests=error`. [GitHub Actions](.github/workflows/ci.yml) runs the CPU suite with OpenBLAS on pull requests and pushes to `master`, using GCC in Release mode (C++11) and Clang in Debug mode (C++17).

### Fused GPU backends

Fusion combines matrix multiplication and filtering in one GPU kernel. It requires CUDA 11.4 or newer, C++17 support in the host and CUDA compilers, and CUTLASS 3.9.2:

```bash
git clone --branch v3.9.2 --depth 1 https://github.com/NVIDIA/cutlass.git third_party/cutlass
cmake -S . -B build-gpu -DBLAMM_CUDA=ON -DBLAMM_FUSED_CUDA=ON \
    -DCUTLASS_ROOT="$PWD/third_party/cutlass"
cmake --build build-gpu --parallel
```

With the default `BLAMM_FUSED_CUDA=AUTO`, CMake enables fusion when its dependencies are available. Set it to `OFF` to use cuBLAS without CUTLASS, or `ON` to require fusion at build time.

By default, GPU scans use fused FP32 on supported devices and fall back to cuBLAS. Set `BLAMM_CUDA_BACKEND` to `fused`, `cublas`, `fp16` or [`int8` for theoretical counts](#gpu-loss-filters) to request a specific backend. An explicit request fails if any selected GPU cannot run that backend.

The optional `fp16` backend requires Tensor Cores and a build targeting compute capability 7.5 or later. Its general score filter rounds motif weights upward and uses FP16 inputs with FP32 accumulation to find candidate matches. When a score is needed, the CPU rescores candidates with the original FP32 weights before applying the usual cutoff and tie checks. This works best with selective thresholds. Reporting most windows can make CPU rescoring expensive.

GPU scans use one scan worker per device by default. Set `BLAMM_CUDA_WORKERS=3` to overlap GPU computation with CPU filtering. Each worker allocates its own CUDA buffers. See [GPU worker tuning](benchmarks/gpu-workers/README.md) for memory use and thread limits.

CUDA builds include code for several GPU generations and PTX for forward compatibility. You can choose targets explicitly with CMake's standard option, for example `-DCMAKE_CUDA_ARCHITECTURES="75;80;86;89;90"`. Older GPUs such as the GTX 1080 Ti need a compatible toolkit such as CUDA 12. CUDA 13 requires Turing or newer GPUs.

## Quick start

Scan a plain or gzip-compressed FASTA file in one command.

```bash
blamm scan -rc -pt 0.0001 motifs.jaspar hg38.fa.gz
```

To try the supplied example from the repository root, run

```bash
cd example
../build/blamm scan -rc -pt 0.0001 motifs.jaspar sequences/fileA.fa
```

Matches are written to `occurrences.gff3` by default. Use `-o matches.bed` for BED6 or add `-c` to scan on GPUs. The `-rc` option searches both strands. Without it, BLAMM searches only the forward strand.

Set the CPU thread budget with `-t`, for example `-t 4`. BLAMM automatically limits OpenBLAS and Intel oneMKL to one thread per call. Other BLAS libraries keep their own threading defaults.

## Inputs and workflow

### Motif input

`scan` and `hist` read [JASPAR count matrices](example/motifs.jaspar) (`.jaspar`) and [MEME DNA probability matrices](https://meme-suite.org/meme/doc/meme-format.html) (`.meme` or `.txt` beginning with `MEME version`).

```bash
blamm scan -rc -pt 0.0001 motifs.meme hg38.fa.gz
```

BLAMM uses the first identifier after `MOTIF` and scales each probability by `nsites` (default 20) before adding pseudocounts. The default background comes from the sequences being scanned. To use the frequencies in the MEME file, pass `--meme-background` to both `hist` and `scan`. These histograms have a separate `.meme-bg.dat` suffix.

### Sequence input

`scan`, `dict` and `hist` accept a FASTA file (`.fa`, `.fasta`, `.fna` or `.fas`, optionally followed by `.gz`). BLAMM treats all records in the file as one group and uses the filename without its extensions as the group name. For example, `hg38.fa.gz` becomes `hg38`.

For multiple files or custom group names, use a manifest such as `sequences.mf`. Each line contains a group name and a FASTA path. You can mix plain and compressed files.

```text
group1 sequences/fileA.fa
group2 sequences/fileB.fa
group1 sequences/fileC.fa
```

Paths are relative to the working directory. Files in the same group share a background nucleotide composition. Use one group for a common background model, or separate groups for different backgrounds. Group names must not contain whitespace.

BLAMM takes each sequence identifier from the FASTA header up to the first whitespace. Use distinct identifiers so matches can be traced back to their sequences.

### Optional preprocessing

`scan` reads a saved dictionary when available. Otherwise it reads the sequences once before scanning to build a dictionary in memory. To save that pass on repeated scans, run

```bash
blamm dict hg38.fa.gz
```

The dictionary `hg38.fa.gz.dict` stores sequence names and nucleotide counts. BLAMM checks the manifest and the identity, size and timestamps of each FASTA file before reusing a dictionary. Older dictionaries without file identities are rebuilt in memory. Run `blamm dict` again before using `--require-precomputed`.

Theoretical `-pt` scans compute probabilities directly from the motif and background. You can skip `hist` for these scans. Run `hist` to plot a theoretical score distribution, or use `hist -e` to estimate a distribution from sampled sequences and **use it for filtering**.

```bash
blamm hist motifs.jaspar hg38.fa.gz
blamm hist -e -l 20000000 motifs.jaspar sequences.mf
```

`-l` sets the number of nucleotides sampled per group (default 10 million). `-b` sets the number of histogram bins (default 250). These options affect empirical cutoffs and plots. Theoretical scan results are independent of both settings. Use `-H path/to/histograms` to write the files into an existing directory and pass the same directory to `scan`.

With `0 < p < 1`, `scan -pt p` uses each compatible empirical histogram it finds. It computes a theoretical cutoff for each remaining motif and strand, including when a file is missing or incompatible. Use `--require-precomputed` to stop before writing output if a dictionary or required histogram is missing or incompatible. This mode still requires matching histogram files for interior p-value thresholds. A theoretical file validates the model, while the scan computes the cutoff in memory. Regenerate empirical histograms with `hist -e` after changing inputs.

Dictionaries and histograms include a checksum of their counts. Each new histogram ends with a `BLAMM-v2` comment identifying its scoring model, including strand, background, PWM weights and pseudocount. Empirical histograms also record the source file identities, sizes and timestamps.

The `hist` command writes separate distributions for the forward strand (`hist_GROUP_MOTIF.dat`) and reverse strand (`hist-rc_GROUP_MOTIF.dat`), each with a `.gnu` plotting script. The two distributions can differ when the background is asymmetric or the sampled sequences favor one strand. A forward-only scan reads only the forward distribution. The filenames retain the full motif identifier, including suffixes such as `__12`.

### Scan options

```bash
blamm scan -rc -pt 0.00001 -o matches.gff3 motifs.jaspar sequences.mf
```

Choose one threshold option:

| Option | Meaning |
| --- | --- |
| `-pt p` | Accept theoretical p-values up to `p`, or use a saved empirical cutoff |
| `-rt f` | Place the threshold at fraction `f` between each motif's minimum and maximum score |
| `-at score` | Use the same absolute score threshold for every motif |

Score thresholds are inclusive. BLAMM checks scores close to zero or the cutoff in double precision on the host to resolve floating-point ties consistently across CPU and CUDA.

For theoretical `-pt`, all words tied at a score share the same p-value. For example, a unique best word of length six under a uniform background has probability `1/4096`. At `-pt 0.0001` that motif has no matches and its threshold is `inf`. At `-pt 0.000244140625` the best word qualifies. The endpoints `-pt 0` and `-pt 1` accept no words and all valid words, respectively.

Useful scan options are `-rc` for both strands, `-t` for the CPU thread budget, `-o` for the output filename, and `-c` for CUDA. To use one GPU explicitly:

```bash
CUDA_VISIBLE_DEVICES=0 blamm scan -c -rc -pt 0.0001 motifs.jaspar sequences.mf
```

Without a device restriction, BLAMM uses all visible GPUs. To select a backend explicitly, use one of the following commands.

```bash
BLAMM_CUDA_BACKEND=cublas blamm scan -c -rc -pt 0.0001 motifs.jaspar sequences.mf
BLAMM_CUDA_BACKEND=fused  blamm scan -c -rc -pt 0.0001 motifs.jaspar sequences.mf
BLAMM_CUDA_BACKEND=fp16   blamm scan -c -rc -pt 0.0001 motifs.jaspar sequences.mf
```

Each module accepts `--help` for the full option list.

### Running in a workflow

Give each job its own output paths when scans share a working directory. For example, this scan writes the two named files and ignores settings and histograms left by other jobs.

```bash
blamm scan -t 4 -rc -pt 1e-4 --quiet --no-config --no-histograms \
    --thresholds-output sample.thresholds.tsv -o sample.gff3.gz motifs.jaspar sample.fa.gz
```

To stream a count table with a specific configuration and leave no output files in the working directory, run

```bash
blamm scan -t 4 -rc -pt 1e-4 --quiet --config workflow.cfg --no-histograms \
    --no-thresholds-output --count -o - motifs.jaspar sample.fa.gz
```

| Option | Commands | Effect |
| --- | --- | --- |
| `-q`, `--quiet` | `scan`, `hist`, `dict` | Suppress progress and routine messages. Warnings and errors still go to stderr. |
| `--config FILE` | `scan`, `hist` | Read only this settings file. A missing or unreadable file is an error. |
| `--no-config` | `scan`, `hist` | Use built-in settings and skip local settings files. |
| `--no-histograms` | `scan` | Ignore saved histograms and use theoretical cutoffs for `-pt`. Dictionary reuse is unchanged. |
| `--thresholds-output FILE` | `scan` | Write the plain-text threshold table to this path instead of `PWMthresholds.txt`. |
| `--no-thresholds-output` | `scan` | Skip the threshold table, leaving any existing table untouched. |

Use only one configuration option and one threshold output option per command. `--no-histograms` cannot be combined with `-H` or `--require-precomputed`.

## Output

BLAMM writes [GFF3](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) to `occurrences.gff3` by default. Choose a `.bed` filename for [BED6](https://samtools.github.io/hts-specs/BEDv1.pdf).

```bash
blamm scan -rc -pt 0.0001 --pvalues -o matches.gff3 motifs.jaspar sequences.mf
blamm scan -rc -pt 0.0001 -o matches.bed motifs.jaspar sequences.mf
```

| Format | Coordinates | First two bases | Motif identifier | Score |
| --- | --- | --- | --- | --- |
| GFF3 | One-based, both ends included | 1–2 | `Name` in column 9 | Raw PWM score |
| BED6 | Zero-based, end excluded | 0–2 | Column 4 | Relative score scaled to 0–1000 |

GFF3 records each match as a `nucleotide_motif` feature. BED6 scales the score between the motif's minimum and maximum for the sequence group and rounds to the nearest integer. Constant scores map to 0. BED chromosome names must contain 1–255 ASCII letters, digits or underscores. Use GFF3 for identifiers such as `NC_000001.11`.

Use `-f bed` or `-f gff3` to override the filename. Without `-o`, `-f bed` writes `occurrences.bed`. Both formats measure coordinates from the beginning of the input sequence on either strand. Match order can vary between runs.

By default, `PWMthresholds.txt` records the group, motif, minimum score, chosen threshold and maximum score. See [workflow options](#running-in-a-workflow) to rename or omit this file.

### Count matches per motif

Use `--count` to skip writing individual matches. For example, to count both strands on a GPU or send CPU counts to stdout, run

```bash
blamm scan -c -rc -pt 1e-4 --count motifs.jaspar hg38.fa
blamm scan -rc -pt 1e-4 --count -o - motifs.jaspar sequences.mf
```

The default output is `counts.tsv`, with columns `group`, `motif`, `forward`, `reverse` and `total`. Each group has one row per motif, including motifs with zero matches. Counts combine all sequences in the group. With `-rc`, a match on both strands at the same position counts twice. Without `-rc`, the reverse count is zero.

The scan uses the same thresholds and tie checks as GFF3 output and writes `PWMthresholds.txt` by default. Use `-o` to choose a destination and `-z` or a `.gz` suffix for compression. The table is always tab-separated. Omit `--pvalues` and `--format` in count mode.

#### GPU loss filters

For theoretical counts, GPU scans skip coordinate lookup and score reconstruction. Set `BLAMM_CUDA_FAST_COUNT=0` to disable this shortcut. Empirical thresholds, absolute and relative score cutoffs, and per-hit output keep their usual scoring path.

With `BLAMM_CUDA_BACKEND=fp16`, BLAMM automatically uses the FP16 loss filter when available. To try the INT8 filter with [the benchmark settings](#counting-matches-without-writing-individual-hits), run the following command on one GPU.

```bash
BLAMM_CUDA_WORKERS=3 BLAMM_CUDA_BACKEND=int8 \
    blamm scan -c -t 6 -rc -pt 1e-4 --count motifs.jaspar hg38.fa
```

The GPU rounds each position's loss from the best score downward. FP16 uses FP32 accumulation and unsigned INT8 uses INT32 accumulation. Rounding can send extra candidates to the CPU. The CPU checks sequence boundaries and applies the original double-precision loss test to every valid candidate.

Both loss filters require the following conditions.

- A [fused CUDA build](#fused-gpu-backends) with a compatible SM 80 or newer kernel for every selected GPU.
- `--count` with fast counting enabled and a theoretical `-pt` strictly between 0 and 1 for every motif and sequence group. Use `--no-histograms` if you intend to ignore saved empirical cutoffs.
- Motifs up to 128 bases and `MATRIX_S_H_GPU` divisible by 128. The default height is 3072.

When these conditions are unmet, `fp16` keeps using its general score filter on supported devices. An explicit `int8` request fails before opening output files. The GPU default remains FP32.

### Pipes and compressed output

Use `-o -` to write matches to stdout. Progress and diagnostics go to stderr. The threshold table remains a separate file unless disabled. A `.gz` suffix enables gzip compression automatically. Use `-z` or `--gzip` to compress stdout or the default output file.

```bash
blamm scan -rc -o matches.bed.gz motifs.jaspar sequences.mf
blamm scan -rc -f bed -o - motifs.jaspar sequences.mf | wc -l
blamm scan -rc --pvalues -z -o - motifs.jaspar sequences.mf > matches.gff3.gz
```

### Per-hit p-values

Add `--pvalues` to include a p-value in GFF3 column 9, for example `Name=MA0001.2;pvalue=5.70320076e-05`. It estimates the probability that a random sequence of the same length would score at least as high for that motif and strand. The model assumes independent bases with the selected background frequencies.

Theoretical `-pt` and `--pvalues` share one probability calculation per motif, strand and background. Dynamic programming sums the probability of each distinct score, starting at the maximum. Filtering stops once the cumulative probability exceeds the cutoff. The calculation uses floating-point arithmetic and groups scores that are indistinguishable at numerical precision.

To bound preprocessing time and memory, BLAMM tracks up to 65,536 distinct scores for lengths up to 10, 8,192 for lengths 11–16, and 2,048 for longer motifs. If more scores are needed, it reports how many distributions use a conservative bound. For these lower scores, BLAMM rounds each position's loss from the best score down on a fine grid. This can only increase the estimated tail probability, up to numerical roundoff. Some borderline hits can therefore be omitted. Adding `--pvalues` leaves the selected matches and raw scores unchanged.

A saved **empirical** histogram uses the original interpolated score cutoff. The reported `--pvalues` still use the theoretical background model and can exceed an empirical `-pt` cutoff.

## CPU and GPU performance

We scanned both strands of the complete human **hg38** reference with all **2,633 non-redundant JASPAR CORE 2026 motifs** at a nominal p-value threshold of 0.0001. The [workload](benchmarks/README.md#workload) follows [Table 3 of the BLAMM paper](https://link.springer.com/article/10.1186/s12859-020-3348-6) with a newer motif collection. BLAMM timings include reading the FASTA file, estimating the background, calculating thresholds, scanning and writing output.

### Counting matches without writing individual hits

With `--count`, BLAMM writes one row per motif with forward and reverse totals. **Every run produced byte-identical count and threshold files**, with 1,780,568,938 matches in total.

| GPU | FP16 baseline | FP16 loss filter | INT8 loss filter |
| --- | ---: | ---: | ---: |
| GeForce RTX 4060 Ti (8 GB) | 115.08 s | 58.09 s (1.98×) | **36.09 s (3.19×)** |
| A100 SXM4 (80 GB) | 66.69 s | 46.50 s (1.43×) | **40.11 s (1.66×)** |
| H100 NVL | 55.45 s | 38.38 s (1.44×) | **34.60 s (1.60×)** |

Speedups compare the [loss filters](#gpu-loss-filters) at `bd136a5` with the FP16 score filter at `25ef908` on the same machine. Each run used one GPU, three scan workers and six CPU threads. For each loss filter on the A100, we report the mean of two runs. All other timings are single runs. H100 timings include candidate counters.

[Reproduce the counts](benchmarks/README.md#reproduce-the-gpu-counts) · [RTX 4060 Ti measurements](benchmarks/rtx4060ti-loss-filters.tsv) · [A100 report](benchmarks/a100-loss-filters/verification.md) · [H100 report](benchmarks/h100-loss-filters/verification.md)

### End-to-end scans with per-hit output

BLAMM scanned hg38 and wrote **135.8 GB of GFF3** to SSD in **4 min 7 s** with FP16 on the RTX 4060 Ti and **19 min 4 s** on the CPU. This earlier comparison used BLAMM `e62a09b`, an Intel Core i7-13700F (16 cores, 24 threads) and Ubuntu 24.04 under WSL2.

**Hit sets and output formats differ across tools.** Each time covers one complete invocation, including the cost of writing uncompressed records.

| Scanner | hg38 time | hg38 matches | Chromosome 1 time | Chromosome 1 matches |
| --- | ---: | ---: | ---: | ---: |
| BLAMM CPU, oneMKL (default height 128) | 1,143.78 s | 1,780,568,938 | 85.27 s | 134,556,472 |
| BLAMM GPU, cuBLAS | 758.72 s | 1,780,568,938 | 59.85 s | 134,556,472 |
| BLAMM GPU, fused FP32 | 278.13 s | 1,780,568,938 | 23.40 s | 134,556,472 |
| BLAMM GPU, fused FP16 | 246.57 s | 1,780,568,938 | 14.60 s | 134,556,472 |
| MOODS 1.9.4.1 (Python) | 1,863.42 s | 3,428,052,500 | 164.44 s | 257,713,480 |
| LightMotif 0.10.1 (Python) | 2,415.69 s | 1,952,230,182 | 191.98 s | 141,708,534 |
| yamtk 2.3.2 | 2,932.46 s | 1,775,694,287 | 231.81 s | 134,151,068 |
| FIMO 5.5.9 | — | — | 5,207.56 s | 133,913,141 |

BLAMM CPU was the fastest CPU workflow in this comparison. On hg38 it was 1.63× as fast as MOODS, which reported 1.93× as many hits. Against yamtk, which reported a similar number of hits, the ratio was 2.56×.

CPU workflows used 24 threads or processes. The MOODS and LightMotif adapters write six-column TSV. FIMO and yamtk report p-values along with their hits. We limited FIMO to chromosome 1 after that run took 87 minutes. The [benchmark report](benchmarks/README.md) explains the differences in reported matches, including how tools handle short motifs.

[Reproduce the comparison](benchmarks/README.md#reproduce) · [Raw measurements](benchmarks/results.tsv) · [CPU optimizations](benchmarks/README.md#what-changed-on-the-cpu) · [JASPAR CORE 2018 results](benchmarks/2018.md)

## Advanced settings

By default, `scan` and `hist` read [`settings.cfg`](example/settings.cfg) from the working directory and fall back to `settings.cnf` when absent. Use `--config FILE` to select a different file or `--no-config` to skip both. Omitted settings use these defaults.

```text
MATRIX_S_W                    250
MATRIX_S_H_CPU                128
MATRIX_S_H_GPU                3072
MATRIX_P_TILE_MIN_ZERO_AREA    4096
PSEUDOCOUNT                   0.25
FLUSHOUTPUT                   100000
```

`MATRIX_S_W` sets the sequence matrix width. CPU scans and empirical histograms use `MATRIX_S_H_CPU`. All CUDA backends use `MATRIX_S_H_GPU`. You can override either height independently. Replace the former shared height setting with these two keys when migrating an existing configuration.

Smaller CPU matrices can improve cache reuse. Taller GPU matrices process more sequence per kernel launch and require more device memory. `MATRIX_P_TILE_MIN_ZERO_AREA` controls motif matrix tiling.

`PSEUDOCOUNT` is added to PFM counts before conversion to PWM weights. `FLUSHOUTPUT` controls how many matches the CPU scanner buffers before writing them.

## Citing BLAMM

If you use BLAMM in your research, please cite the original paper. Use GitHub’s **Cite this repository** menu to copy the citation in APA or BibTeX format, or download the [citation metadata](CITATION.cff).

Fostier, J. [BLAMM: BLAS-based algorithm for finding position weight matrix occurrences in DNA sequences on CPUs and GPUs](https://link.springer.com/article/10.1186/s12859-020-3348-6). *BMC Bioinformatics* **21** (Suppl 2), 81 (2020).

## Author and license

Jan Fostier, Ghent University – imec.

BLAMM is licensed under [GNU GPL version 3](LICENSE). The optional CUDA fusion implementation includes code adapted from CUTLASS under its [BSD 3-Clause license](src/cuda/CUTLASS-LICENSE.txt).
