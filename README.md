# BLAMM — BLAS Accelerated Motif Matching

BLAMM finds position weight matrix (PWM) matches in DNA sequences. It scans on CPUs using BLAS, or on NVIDIA GPUs using cuBLAS or optional fused FP32 and FP16 kernels.

See the [changelog](CHANGELOG.md) for what’s new in version 1.1.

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

### Fused GPU backends

Fusion combines matrix multiplication and filtering in one GPU kernel. It requires CUDA 11.4 or newer, C++17 support in the host and CUDA compilers, and CUTLASS 3.9.2:

```bash
git clone --branch v3.9.2 --depth 1 https://github.com/NVIDIA/cutlass.git third_party/cutlass
cmake -S . -B build-gpu -DBLAMM_CUDA=ON -DBLAMM_FUSED_CUDA=ON \
    -DCUTLASS_ROOT="$PWD/third_party/cutlass"
cmake --build build-gpu --parallel
```

`BLAMM_FUSED_CUDA` defaults to `AUTO`: fusion is enabled when its dependencies are available. Set it to `OFF` to use cuBLAS without CUTLASS, or `ON` to require fusion at build time.

By default, GPU scans use fused FP32 on supported devices and fall back to cuBLAS. Set `BLAMM_CUDA_BACKEND` to `fused`, `cublas` or `fp16` to request a specific backend. An explicit request fails if any selected GPU cannot run that backend.

The optional `fp16` backend requires Tensor Cores and a build targeting compute capability 7.5 or later. It rounds motif weights upward and uses FP16 inputs with FP32 accumulation to find candidate matches. The CPU rescores candidates with the original FP32 weights before applying the usual cutoff and tie checks. This works best with selective thresholds. Reporting most windows can make CPU rescoring expensive.

CUDA builds include code for several GPU generations and PTX for forward compatibility. You can choose targets explicitly with CMake's standard option, for example `-DCMAKE_CUDA_ARCHITECTURES="75;80;86;89;90"`. Older GPUs such as the GTX 1080 Ti need a compatible toolkit such as CUDA 12; CUDA 13 requires Turing or newer GPUs.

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

Set BLAMM's worker count with `-t`, for example `-t 4`. BLAMM automatically limits OpenBLAS and Intel oneMKL to one thread per call. Other BLAS libraries keep their own threading defaults.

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

Useful scan options are `-rc` for both strands, `-t` for the worker count, `-o` for the output filename, and `-c` for CUDA. To use one GPU explicitly:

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

`PWMthresholds.txt` records the group, motif, minimum score, chosen threshold and maximum score.

### Count matches per motif

Use `--count` to skip writing individual matches. For example, to count both strands on a GPU or send CPU counts to stdout, run

```bash
blamm scan -c -rc -pt 1e-4 --count motifs.jaspar hg38.fa
blamm scan -rc -pt 1e-4 --count -o - motifs.jaspar sequences.mf
```

The default output is `counts.tsv`, with columns `group`, `motif`, `forward`, `reverse` and `total`. Each group has one row per motif, including motifs with zero matches. Counts combine all sequences in the group. With `-rc`, a match on both strands at the same position counts twice. Without `-rc`, the reverse count is zero.

The scan uses the same thresholds and tie checks as GFF3 output and still writes `PWMthresholds.txt`. Use `-o` to choose a destination and `-z` or a `.gz` suffix for compression. The table is always tab-separated. Omit `--pvalues` and `--format` in count mode.

### Pipes and compressed output

Use `-o -` to write matches to stdout. Progress and diagnostics go to stderr, and `PWMthresholds.txt` stays in the working directory. A `.gz` suffix enables gzip compression automatically. Use `-z` or `--gzip` to compress stdout or the default output file.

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

We ran the whole-genome benchmark from [Table 3 of the BLAMM paper](https://link.springer.com/article/10.1186/s12859-020-3348-6) at `-pt 1e-4`. Each run scanned both strands of the complete [GATK hg38 reference](https://gatk.broadinstitute.org/hc/en-us/articles/360035890811-Resource-bundle) with all 1,404 non-redundant [JASPAR CORE 2018](https://jaspar2018.genereg.net/downloads/) motifs. The 3,366 reference sequences contain 3,043,453,468 A/C/G/T bases.

| Backend | Default matrix height | Wall time | Speedup over CPU |
| --- | ---: | ---: | ---: |
| CPU (oneMKL) | 128 | 30 min 00 s | 1.0× |
| GPU (cuBLAS) | 3072 | 7 min 43 s | 3.9× |
| GPU (fused FP32) | 3072 | 3 min 33 s | 8.5× |
| GPU (fused FP16) | 3072 | 2 min 37 s | 11.4× |

We used an Intel Core i7-13700F (16 cores, 24 threads) and one NVIDIA GeForce RTX 4060 Ti (8 GB) under Ubuntu 24.04 on WSL2. All four runs used BLAMM’s default matrix sizes and 24 CPU workers.

Wall time measured with GNU `time` covers one `scan` per backend, including FASTA input, background estimation, threshold calculation and writing uncompressed GFF3 to SSD. All four runs reported 994,008,922 matches and wrote about 76 GB each. BLAMM counts each motif and strand separately, including overlapping matches.

Fused FP16 was 1.35× as fast as fused FP32 on this workload. The two fused backends produced identical GFF3 records, including scores, after accounting for output order.

<details>
<summary>Reproduce the benchmark</summary>

We used Release builds with oneMKL 2025.3, CUDA 13.0 and CUTLASS 3.9.2. The CPU and cuBLAS timings come from commit `c92970c`, fused FP16 from `70e5bfe` and fused FP32 from `1f20a1b`. Batching up to 128 sequence offsets per kernel launch reduced fused FP32 wall time by 35% from 5 min 26 s at `70e5bfe`. Peak host memory rose from 583 MiB to 1,024 MiB.

Follow the [fused GPU build instructions](#fused-gpu-backends), adding `-DBLA_VENDOR=Intel10_64_dyn -DBLAMM_USE_MKL_BATCH=ON -DCMAKE_CUDA_ARCHITECTURES=89` to the CMake command.

Run from the repository root in Bash with at least 80 GB of free space. The thread limits below apply to individual BLAS calls. BLAMM uses its own worker threads. The commands create a fresh directory without a settings file, dictionary or histograms. Each scan replaces `occurrences.gff3`.

```bash
(
    set -e
    blamm="$PWD/build-gpu/blamm"
    mkdir hg38-benchmark
    cd hg38-benchmark
    curl -fL https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta -o hg38.fa
    curl -fL https://jaspar2018.genereg.net/download/data/2018/CORE/JASPAR2018_CORE_non-redundant_pfms_jaspar.txt -o motifs.jaspar

    export MKL_THREADING_LAYER=GNU OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    /usr/bin/time -f "%e s" env BLAMM_CUDA_BACKEND=fp16 "$blamm" scan -c -rc -pt 1e-4 motifs.jaspar hg38.fa
    /usr/bin/time -f "%e s, %M KiB peak RSS" env BLAMM_CUDA_BACKEND=fused "$blamm" scan -c -rc -pt 1e-4 motifs.jaspar hg38.fa
    /usr/bin/time -f "%e s" env BLAMM_CUDA_BACKEND=cublas "$blamm" scan -c -rc -pt 1e-4 motifs.jaspar hg38.fa
    /usr/bin/time -f "%e s" "$blamm" scan -rc -pt 1e-4 motifs.jaspar hg38.fa
)
```

</details>

## Advanced settings

BLAMM reads [`settings.cfg`](example/settings.cfg) from the working directory. If this file is absent, it looks for `settings.cnf`. Omitted settings use these defaults.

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

If you use BLAMM in your research, please cite the original paper.

Fostier, J. [BLAMM: BLAS-based algorithm for finding position weight matrix occurrences in DNA sequences on CPUs and GPUs](https://link.springer.com/article/10.1186/s12859-020-3348-6). *BMC Bioinformatics* **21** (Suppl 2), 81 (2020).

## Author and license

Jan Fostier, Ghent University – imec.

BLAMM is licensed under [GNU GPL version 3](LICENSE). The optional CUDA fusion implementation includes code adapted from CUTLASS under its [BSD 3-Clause license](src/cuda/CUTLASS-LICENSE.txt).
