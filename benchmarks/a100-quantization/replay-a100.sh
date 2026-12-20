#!/usr/bin/env bash
# Run with bash replay-a100.sh <BLAMM Git checkout> <data directory> <CUTLASS 3.9.2>
set -eo pipefail
if (( $# != 3 )); then
    echo "Usage: $0 REPO DATA CUTLASS" >&2
    exit 2
fi
repo=$(realpath "$1")
data=$(realpath "$2")
cutlass=$(realpath "$3")
scripts=$(realpath "$(dirname "$0")")
root=$(mktemp -d /tmp/blamm-sm80.XXXXXX)
echo "$root"
cd "$root"
mkdir src work runs
git -C "$repo" archive a7af7d95ce29a35800213fa95c6511a14017be92 | tar -xf - -C src
q=$root/src/benchmarks/h100-quantization
work=$root/work
export base=$work/build
git -C "$repo" archive faf85d56d022a5219d7acfb7b37edccc0d16437c | tar -xf - -C "$work"
cp "$scripts"/{ampere.patch,summarize.py} .
cp src/benchmarks/gpu-workers/results.tsv reference.tsv
cp "$q/results.tsv" hopper.tsv
(cd "$data" && sed -n '/^sha256sum -c/,$p' "$root/src/benchmarks/setup.sh" | bash)
cp "$q"/{compile.sh,run.sh,link.py,env.sh} "$work/"
cp "$q"/kernels/{q.h,q-v2.cu} "$work/src/cuda/"
cd "$work"
source env.sh
cmake -G "Unix Makefiles" -S . -B "$base" -DCMAKE_BUILD_TYPE=Release \
  -DBLA_VENDOR=Intel10_64_dyn -DBLAMM_USE_MKL_BATCH=ON \
  -DBLAMM_CUDA=ON -DBLAMM_FUSED_CUDA=ON -DCUTLASS_ROOT="$cutlass" \
  -DCMAKE_CUDA_ARCHITECTURES=80
cmake --build "$base" --target blamm --parallel 8
patch -p1 < "$q/host.patch"
patch -p1 < "$q/sm80.patch"
nvcc -arch=sm_80 -std=c++17 -O3 -DNDEBUG -I"$cutlass/include" -c src/cuda/fused.cu -o sm80.o
python3 link.py sm80 cuda/fused.cu=sm80.o
bash compile.sh host
cp src/cuda/q-v2.cu src/cuda/q-a100.cu
patch src/cuda/q-a100.cu < "$root/ampere.patch"
nvcc -arch=sm_80 -std=c++17 -O3 -DNDEBUG -Xptxas=-v -c src/cuda/q-a100.cu -o q80.o
python3 link.py qbench pwmscan.cpp=host.o +=q80.o
python3 link.py sm80counts cuda/fused.cu=sm80.o pwmscan.cpp=host.o +=q80.o
for bin in qbench sm80counts; do
 cuobjdump -sass "$bin" >"../$bin.sass"
 grep -oE '(H|I)MMA[^ ]*' "../$bin.sass" |sort |uniq -c
done
cd "$root"
run_trial() (
  local ref=$1 trial=$2 rep=$3 bin=$root/work/qbench
  if [[ $trial == sm80 ]]; then bin=$root/work/sm80counts; fi
  export TRIAL=$trial
  local path=$root/runs/$ref-$trial-$rep
  mkdir "$path"; cd "$path"
  echo "$ref $trial $rep $(date -u)"
  /usr/bin/time -f '%e %U %S %M' -o usage "$bin" scan -t 6 -c -rc -pt 1e-4 --count -o hits.tsv "$data/core.jaspar" "$data/$ref.fa" >log 2>&1
  grep -q '3 scan worker' log
  test "$(grep -c CANDIDATES log)" -eq 3
  awk -F '\t' -v ref="$ref" '$1=="H100" && $2=="branch" && $3==ref && $4=="fp16" && $7==3 && $8==1 {print $14 "  PWMthresholds.txt"; print $15 "  hits.tsv"}' "$root/src/benchmarks/gpu-workers/results.tsv" | sha256sum -c -
  cat usage
  grep 'Counted ' log
  touch validated
)
for t in fp16 half u8 sm80;do run_trial chr1 "$t" 1;done
for t in sm80 u8 half fp16;do run_trial chr1 "$t" 2;done
for t in fp16 half u8 sm80;do run_trial hg38 "$t" 1;done
for t in sm80 half fp16;do run_trial hg38 "$t" 2;done
python3 summarize.py
