set -eo pipefail
source env.sh
if [[ $1 == host ]]; then
  flags="$base/CMakeFiles/blamm.dir/flags.make"
  c++ $(sed -n 's/^CXX_.* = //p' "$flags") -c src/pwmscan.cpp -o host.o
else
  nvcc -gencode arch=compute_90a,code=sm_90a -I"$cutlass/include" -std=c++17 -O3 -DNDEBUG -Xptxas=-v -c src/cuda/q.cu -o q.o
  python3 link.py qbench pwmscan.cpp=host.o +=q.o
fi
