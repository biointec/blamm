# Changelog

## 2.0.0 — Unreleased

BLAMM 2.0.0 adds faster GPU counts, direct FASTA input and workflow options. When upgrading from 1.x, check your output parser, matrix height settings and build dependencies.

### Breaking changes

- Replaced `MATRIX_S_H` with `MATRIX_S_H_CPU` (default 128) and `MATRIX_S_H_GPU` (default 3072). Set both keys to keep a custom height on both backends. BLAMM reads `settings.cfg` first and falls back to `settings.cnf` when absent.
- Replaced the custom match format with GFF3. Scans now write `occurrences.gff3` by default. Scripts reading the former `occurrences.txt` format should skip the GFF3 header, read the motif identifier from `Name` in column 9, and subtract 1 from the start to recover the previous coordinates. The end stays the same.
- Building BLAMM now requires CMake 3.22 or newer and zlib 1.2.9 or newer.

### Added

- [Count-only scans](README.md#count-matches-per-motif) with `--count` report forward and reverse totals for every motif in each sequence group.
- Automatic selection of one to three scan workers per GPU based on group size, CPU threads and available GPU memory. Set `BLAMM_CUDA_WORKERS` to override it.
- Workflow options to redirect or skip the scan threshold table, ignore saved histograms, select or disable settings files and suppress routine messages. See [Running in a workflow](README.md#running-in-a-workflow).
- MEME DNA motif input for `scan` and `hist`. Use `--meme-background` to score matches and calculate probabilities using the frequencies in the motif file.
- Direct FASTA and gzip-compressed FASTA input for `scan`, `dict` and `hist`. Scans compute missing dictionaries and theoretical score histograms in memory, so a single command can scan a genome.
- Scan output to stdout with `-o -` and gzip compression with `-z` or a `.gz` filename. Both options work with GFF3 and BED6.
- Optional per-hit p-values in GFF3 output with `blamm scan --pvalues`.
- BED6 output with zero-based, half-open coordinates and scores scaled to 0–1000. Use `-o matches.bed` or `--format bed`.
- Optional fused FP32 GPU backend that combines matrix multiplication and filtering. In the chromosome 1 benchmark with 1,404 motifs on an RTX 4060 Ti, it was approximately **1.5× faster** than cuBLAS with separate filtering.
- Automatic [GPU filter selection](README.md#gpu-defaults) for theoretical p-value scans. Eligible counts use unsigned INT8 on compute capability 8.0 or later. Per-hit scans use FP16 with FP32 accumulation and rescoring on compute capability 7.5 or later. Other scans fall back to fused FP32 or cuBLAS.
- [FP16 and INT8 loss filters](README.md#gpu-loss-filters) for theoretical counts. The CPU verifies candidates with the original loss table. Set `BLAMM_CUDA_BACKEND` to request a specific backend.
- CUDA builds targeting multiple GPU generations, with PTX for forward compatibility.
- CTest integration for the existing tests and new CUDA backend checks.

### Changed

- CPU scans reuse score storage across motif tiles and use SSE on x86 or NEON on AArch64 to skip groups of scores below the threshold.
- BLAMM now limits OpenBLAS and Intel oneMKL to one thread per call so `-t` controls CPU parallelism without shell configuration.
- Modernized the build with native CMake CUDA support, target-scoped compiler settings, and standard BLAS and CUDA dependency targets.
- Removed the Fortran compiler requirement by detecting the BLAS library's SGEMM symbol directly.
- Added explicit build options for CPU-only, cuBLAS, and fused CUDA configurations. Compatible CUDA builds automatically locate or download CUTLASS 3.9.2 and verify the download with SHA-256. Use `-DBLAMM_FETCH_CUTLASS=OFF` for offline builds.
- CMake reports the build type, BLAS library, CUDA and CUTLASS versions, and available GPU filters.
- Rewrote the README with current build instructions, a clearer scanning workflow, and updated dependency guidance.

### Fixed

- Scans now validate PWM weights for every sequence group before opening output files or streaming results. Invalid weights leave existing results and thresholds untouched.
- Corrected probability accumulation in theoretical score histograms and preserved more precision when saving them.
- Corrected matching at threshold boundaries, including maximum-score matching and constant-score motifs.
- Fixed scanning of lowercase DNA and FASTA files with Windows line endings.
- Included thresholds for motifs longer than the input sequences.
- Improved reporting of invalid thresholds, unavailable CUDA devices, and output-file failures.
- Fixed a build failure when switching an existing CMake build directory from C++17 to C++11.
