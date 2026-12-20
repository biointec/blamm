#!/usr/bin/env bash
# Run at the checkout root with the data and CUTLASS paths.
set -eo pipefail
q=$(realpath "$(dirname "$0")")
export data=$(realpath "$1")
export cutlass=$(realpath "$2")
export reference="$q/../gpu-workers/results.tsv"
work=$(mktemp -d /tmp/blamm-q.XXXXXX)
echo "$work"
git archive faf85d5 | tar -x -C "$work"
cp "$q"/{compile.sh,run.sh,link.py,env.sh} "$work/"
cp "$q"/kernels/{q.h,q.cu,wg.cuh,q-v1.cu,q-v2.cu} "$work/src/cuda/"
cd "$work"
source env.sh
export base="$work/build"
cmake -G "Unix Makefiles" -S . -B "$base" -DCMAKE_BUILD_TYPE=Release \
  -DBLA_VENDOR=Intel10_64_dyn -DBLAMM_USE_MKL_BATCH=ON \
  -DBLAMM_CUDA=ON -DBLAMM_FUSED_CUDA=ON -DCUTLASS_ROOT="$cutlass" \
  -DCMAKE_CUDA_ARCHITECTURES=90
cmake --build "$base" --target blamm --parallel 6
patch -p1 < "$q/host.patch"
patch -p1 < "$q/sm80.patch"
nvcc -arch=sm_90 -std=c++17 -O3 -DNDEBUG -I"$cutlass/include" -c src/cuda/fused.cu -o sm80.o
python3 link.py sm80 cuda/fused.cu=sm80.o
bash run.sh chr1 sm80

# Early warp-only builds used sm_90 without the Hopper warp-group instructions.
function build_warp_trial() {
    nvcc -arch=sm_90 -std=c++17 -O3 -DNDEBUG -Xptxas=-v -c "$work/src/cuda/$1.cu" -o q.o
    python3 link.py qbench pwmscan.cpp=host.o +=q.o
}
patch -p1 < "$q/kernels/v1-host.patch"
sed -i 's/bool fp8, halfMode;/bool fp8;/' src/cuda/q.h
bash compile.sh host
build_warp_trial q-v1
bash run.sh chr1 fp16 u8 e4m3
bash run.sh hg38 u8 e4m3
patch -R -p1 < "$q/kernels/v1-host.patch"
cp "$q/kernels/q.h" src/cuda/
bash compile.sh host
build_warp_trial q-v2
bash run.sh chr1 half sm80warm fp16warm
bash run.sh hg38 half

# The final build requires SM 90a and executes native FP8 and U8 WGMMA.
bash compile.sh gpu
bash run.sh chr1 e4m3wg u8wg
bash run.sh hg38 e4m3wg u8wg
