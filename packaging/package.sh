#!/usr/bin/env bash
# Run from the repository root, with a clean source tree as the second argument.
set -euo pipefail

platform=$1
source_dir=$(cd "$2" && pwd)
tag=${3:-}
work=$(mktemp -d)
trap 'rm -r "$work"' EXIT
prefix=$work/install
mkdir "$prefix"
export OPENBLAS_NUM_THREADS=1

case "$platform" in
    linux-x86_64-cpu|linux-x86_64-cuda12)
        variant=${platform##*-}
        image="blamm-build:$variant"
        docker build --build-arg VARIANT="$variant" -f Dockerfile -t "$image" "$source_dir"
        container=$(docker create "$image")
        docker cp "$container:/opt/blamm/." "$prefix/"
        docker rm "$container"
        if [[ $variant == cpu ]]; then
            file "$prefix/bin/blamm" | grep 'statically linked'
        else
            readelf -d "$prefix/bin/blamm" | grep -F 'libcublas.so.12'
        fi
        runner=(docker run --rm "$image")
        ;;
    macos-arm64)
        [[ $(uname -m) == arm64 ]]
        cmake -S "$source_dir" -B "$work/build" -DBLAMM_CUDA=OFF -DBLA_VENDOR=Apple \
            -DCMAKE_OSX_DEPLOYMENT_TARGET=13.0 -DCMAKE_REQUIRE_FIND_PACKAGE_Python3=ON
        cmake --build "$work/build" --parallel 3
        ctest --test-dir "$work/build" --output-on-failure --no-tests=error
        cmake --install "$work/build" --prefix "$prefix"
        # Reject dependencies on libraries installed only on the build runner.
        otool -L "$prefix/bin/blamm" | awk 'NR > 1 && $1 !~ /^\/(usr\/lib|System\/Library)\// {print; exit 1}'
        runner=("$prefix/bin/blamm")
        ;;
    *) echo "Unsupported platform: $platform" >&2; exit 1 ;;
esac

version=$("${runner[@]}" --version | awk '/-- version / {print $NF}')
[[ $version =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]]
if [[ -n $tag && $tag != "v$version" ]]; then
    echo "Tag $tag does not match BLAMM $version" >&2
    exit 1
fi
name=blamm-$version-$platform
mv "$prefix" "$work/$name"
mkdir -p dist
tar -czf "dist/$name.tar.gz" -C "$work" "$name"
