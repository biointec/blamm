# Changelog

## 1.1.0 — Unreleased

Version 1.1 brings faster GPU scanning, a simpler build system, and improvements to input handling and scoring correctness.

### Added

- Optional fused FP32 GPU backend that combines matrix multiplication and filtering. In the chromosome 1 benchmark with 1,404 motifs on an RTX 4060 Ti, it was approximately **1.5× faster** than cuBLAS with separate filtering.
- Automatic selection of the fused backend on supported GPUs, with cuBLAS fallback. Set `BLAMM_CUDA_BACKEND` to `auto`, `fused`, or `cublas` to control selection.
- CUDA builds targeting multiple GPU generations, with PTX for forward compatibility.
- CTest integration for the existing tests and new CUDA backend checks.

### Changed

- Modernized the build with native CMake CUDA support, target-scoped compiler settings, and standard BLAS and CUDA dependency targets. **CMake 3.22 or newer is now required.**
- Removed the Fortran compiler requirement by detecting the BLAS library's SGEMM symbol directly.
- Added explicit build options for CPU-only, cuBLAS, and fused CUDA configurations. The fused backend requires CUTLASS 3.9.2, CUDA 11.4 or newer, and C++17 support.
- Rewrote the README with current build instructions, a clearer scanning workflow, and updated dependency guidance.
- Clarified the output format and its zero-based, half-open coordinates.

### Fixed

- Corrected probability accumulation in theoretical score histograms and preserved more precision when saving them.
- Corrected matching at threshold boundaries, including maximum-score matching and constant-score motifs.
- Fixed scanning of lowercase DNA and FASTA files with Windows line endings.
- Included thresholds for motifs longer than the input sequences.
- Improved reporting of invalid thresholds, unavailable CUDA devices, and output-file failures.
