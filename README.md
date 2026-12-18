# BLAMM — BLAS Accelerated Motif Matching

BLAMM finds position weight matrix (PWM) matches in DNA sequences. It scans on CPUs using BLAS, or on NVIDIA GPUs using cuBLAS and an optional fused FP32 kernel.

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

### Fused FP32 GPU backend

Fusion combines matrix multiplication and filtering in one GPU kernel. It requires CUDA 11.4 or newer, C++17 support in the host and CUDA compilers, and CUTLASS 3.9.2:

```bash
git clone --branch v3.9.2 --depth 1 https://github.com/NVIDIA/cutlass.git third_party/cutlass
cmake -S . -B build-gpu -DBLAMM_CUDA=ON -DBLAMM_FUSED_CUDA=ON \
    -DCUTLASS_ROOT="$PWD/third_party/cutlass"
cmake --build build-gpu --parallel
```

`BLAMM_FUSED_CUDA` defaults to `AUTO`: fusion is enabled when its dependencies are available. Set it to `OFF` to use cuBLAS without CUTLASS, or `ON` to require fusion at build time.

GPU scans select fusion on supported devices and otherwise use cuBLAS. The `BLAMM_CUDA_BACKEND` environment variable can override that choice with `cublas` or `fused`.

CUDA builds include code for several GPU generations and PTX for forward compatibility. You can choose targets explicitly with CMake's standard option, for example `-DCMAKE_CUDA_ARCHITECTURES="75;80;86;89;90"`. Older GPUs such as the GTX 1080 Ti need a compatible toolkit such as CUDA 12; CUDA 13 requires Turing or newer GPUs.

## Quick start

From the repository root, run the supplied example:

```bash
cd example
export OPENBLAS_NUM_THREADS=1
../build/blamm dict sequences.mf
../build/blamm hist motifs.jaspar sequences.mf
../build/blamm scan -rc -pt 0.0001 motifs.jaspar sequences.mf
```

Matches are written to `occurrences.gff3` by default. Use `-o matches.bed` for BED6 or add `-c` to scan on GPUs. The `-rc` option searches both strands. Without it, BLAMM searches only the forward strand.

BLAMM has its own worker threads. Keep your BLAS library at one thread per call using `OPENBLAS_NUM_THREADS=1` for OpenBLAS, or `MKL_NUM_THREADS=1` for oneMKL. Set BLAMM's worker count with `-t`, for example `-t 4`.

## Inputs and workflow

### 1. Prepare the sequence dictionary

List your FASTA files in a manifest, with a group name followed by a filename:

```text
group1 sequences/fileA.fa
group2 sequences/fileB.fa
group1 sequences/fileC.fa
```

Paths are relative to the working directory. Files in the same group share a background nucleotide composition. Use one group for a common background model, or separate groups for different backgrounds. Group names must not contain whitespace.

FASTA sequence identifiers are taken from the header up to the first whitespace. Use distinct identifiers so matches can be traced back to their sequences.

```bash
blamm dict sequences.mf
```

This creates `sequences.mf.dict`, containing sequence information and each group's nucleotide composition.

### 2. Prepare motif score histograms

Put the position frequency matrices (PFMs) in one `.jaspar` file; see [the example motifs](example/motifs.jaspar).

```bash
blamm hist motifs.jaspar sequences.mf
```

BLAMM computes a score distribution for each motif and background group. These histograms are needed when scanning with a p-value threshold.

By default, histograms are theoretical distributions computed from the background nucleotide probabilities. To estimate them from the input sequences instead:

```bash
blamm hist -e -l 20000000 motifs.jaspar sequences.mf
```

`-l` sets the number of nucleotides sampled per group; its default is 10 million. `-b` sets the number of histogram bins, with a default of 250. Use `-H path/to/histograms` to write the files into an existing directory.

Each histogram produces a `hist_GROUP_MOTIF.dat` data file and a `.gnu` plotting script for gnuplot.

### 3. Scan for matches

```bash
blamm scan -rc -pt 0.00001 -o matches.gff3 motifs.jaspar sequences.mf
```

Choose one threshold option:

| Option | Meaning |
| --- | --- |
| `-pt p` | Convert a p-value into a score threshold for each motif using its histogram |
| `-rt f` | Place the threshold at fraction `f` between each motif's minimum and maximum score |
| `-at score` | Use the same absolute score threshold for every motif |

Histograms are needed only for `-pt`. If they are stored elsewhere, pass the same `-H` directory to the scan command.

Useful scan options are `-rc` for both strands, `-t` for the worker count, `-o` for the output filename, and `-c` for CUDA. To use one GPU explicitly:

```bash
CUDA_VISIBLE_DEVICES=0 blamm scan -c -rc -pt 0.0001 motifs.jaspar sequences.mf
```

Without a device restriction, BLAMM uses all visible GPUs. To select cuBLAS explicitly:

```bash
BLAMM_CUDA_BACKEND=cublas blamm scan -c -rc -pt 0.0001 motifs.jaspar sequences.mf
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

### Pipes and compressed output

Use `-o -` to write matches to stdout. Progress and diagnostics go to stderr, and `PWMthresholds.txt` stays in the working directory. A `.gz` suffix enables gzip compression automatically. Use `-z` or `--gzip` to compress stdout or the default output file.

```bash
blamm scan -rc -o matches.bed.gz motifs.jaspar sequences.mf
blamm scan -rc -f bed -o - motifs.jaspar sequences.mf | wc -l
blamm scan -rc --pvalues -z -o - motifs.jaspar sequences.mf > matches.gff3.gz
```

### Per-hit p-values

Add `--pvalues` to include a p-value in GFF3 column 9, for example `Name=MA0001.2;pvalue=5.70320076e-05`. It estimates the probability that a random sequence of the same length would score at least as high for that motif and strand. The model assumes independent bases with the sequence group's nucleotide frequencies.

BLAMM uses dynamic programming to compute probabilities for the 1,024 highest distinct PWM scores directly. For lower scores, it uses a fine score grid to limit memory use. Reporting works with any threshold and leaves matches and raw scores unchanged. Since `-pt` uses a separate histogram for filtering, a reported p-value can exceed the requested cutoff.

## Advanced settings

BLAMM reads `settings.cnf` from the working directory when present. Its defaults are:

```text
MATRIX_S_W                    250
MATRIX_S_H                    1000
MATRIX_P_TILE_MIN_ZERO_AREA    4096
PSEUDOCOUNT                   0.25
FLUSHOUTPUT                   100000
```

`MATRIX_S_W` and `MATRIX_S_H` control the sequence matrix dimensions. `MATRIX_P_TILE_MIN_ZERO_AREA` controls motif matrix tiling. These settings affect memory use and performance; the best values depend on the workload and hardware.

`PSEUDOCOUNT` is added to PFM counts before conversion to PWM weights. `FLUSHOUTPUT` controls how many matches the CPU scanner buffers before writing them.

## Author and license

Jan Fostier, Ghent University – imec.

BLAMM is licensed under [GNU GPL version 3](LICENSE). The optional CUDA fusion implementation includes code adapted from CUTLASS under its [BSD 3-Clause license](src/cuda/CUTLASS-LICENSE.txt).
