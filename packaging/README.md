# Installing BLAMM

## Prebuilt binaries

Open [GitHub Releases](https://github.com/biointec/blamm/releases) and look under **Assets** for your platform and `SHA256SUMS`. If a release only lists source archives, use the [source build](../README.md#build) or [build a Docker image](#docker) from the current repository.

| Archive suffix | Requirements |
| --- | --- |
| `linux-x86_64-cpu.tar.gz` | 64-bit x86 Linux. This executable is statically linked and includes OpenBLAS and zlib. |
| `linux-x86_64-cuda12.tar.gz` | 64-bit x86 Linux with glibc 2.35 or later, a compatible NVIDIA driver, the CUDA 12 runtime and cuBLAS 12. Built with CUDA 12.8. |
| `macos-arm64.tar.gz` | Apple Silicon with macOS 13 or later. Uses Apple Accelerate. The executable is not notarized. |

Download one archive and the checksum file. In the download directory, set `package` to the archive name without `.tar.gz` and check its checksum. This example uses the Linux CPU build.

```bash
package=blamm-2.0.0-linux-x86_64-cpu
grep -F "  $package.tar.gz" SHA256SUMS | sha256sum -c -
```

Check that the checksum reports `OK` before extracting. On macOS, use `shasum -a 256 -c -` in place of `sha256sum -c -`.

```bash
tar -xzf "$package.tar.gz"
export PATH="$PWD/$package/bin:$PATH"
blamm --version
```

The PATH change lasts for this shell. See [scan examples](../README.md#scan-your-own-sequences) for how to use your own files.

## Docker

The Linux x86-64 images use `blamm` as the entry point. Mount your input directory at `/data` so outputs appear alongside your files. The `--user` option keeps ownership of those files with your account.

Once the images are public in [GitHub Container Registry](https://github.com/biointec/blamm/pkgs/container/blamm), you can run a scan from your data directory.

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/data" \
    ghcr.io/biointec/blamm:2.0.0-cpu scan -rc -pt 0.0001 motifs.jaspar genome.fa.gz
```

For GPU scans, the container supplies the CUDA runtime and cuBLAS. The host needs an NVIDIA driver and Docker with [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html) configured. Pass `--gpus all` to Docker and `-c` to BLAMM.

```bash
docker run --rm --gpus all --user "$(id -u):$(id -g)" -v "$PWD:/data" \
    ghcr.io/biointec/blamm:2.0.0-cuda12 scan -c -rc -pt 0.0001 motifs.jaspar genome.fa.gz
```

To build locally from the repository root with Docker BuildKit, run either command and substitute the local image name above.

```bash
docker build -t blamm:cpu .
docker build --build-arg VARIANT=cuda12 -t blamm:cuda12 .
```

## Bioconda

The [CPU recipe](bioconda/meta.yaml) builds from the published source archive. Once Bioconda has accepted and published it, install in a new environment with

```bash
conda create -n blamm --override-channels -c conda-forge -c bioconda --strict-channel-priority blamm
conda activate blamm
blamm --version
```

## For maintainers

The [Release packages workflow](../.github/workflows/release.yml) runs when you publish a stable GitHub Release tagged `vMAJOR.MINOR.PATCH`. Pushing a tag alone does not publish packages. Pull requests changing the packaging files build the archives without publishing. Linux builds run CPU tests in Docker. The CUDA image includes the fused kernels, but GitHub's standard runners have no GPU for device tests.

- **Existing release** — For `v2.0.0`, select **Actions → Release packages → Run workflow** on `master` and enter `v2.0.0`. The workflow uses the packaging files on `master` and the source at the tag. It checks the executable version against the tag. Keep the existing tag in place.
- **Publishing** — The workflow uses the repository token with write access to contents and packages. After all three builds pass, it pushes both versioned images and attaches the archives and checksums to the release. On first publication, check the [package visibility](https://docs.github.com/en/packages/working-with-a-github-packages-registry/working-with-the-container-registry#pushing-container-images) and make the package public for anonymous pulls.
- **Bioconda** — Submit `bioconda/meta.yaml` and `bioconda/build.sh` under `recipes/blamm/` in a [Bioconda pull request](https://bioconda.github.io/contributor/workflow.html). For new versions, update the version and SHA-256 of the GitHub tag archive and reset the build number to zero. For recipe-only fixes, increment the build number.

To test the recipe locally on Linux x86-64 with `conda-build`, run the following from the repository root. The explicit variant supplies the C standard library settings normally provided by the channel.

```bash
conda build --no-anaconda-upload --override-channels -c conda-forge \
    --variants '{"c_stdlib":"sysroot","c_stdlib_version":"2.17"}' packaging/bioconda
```
