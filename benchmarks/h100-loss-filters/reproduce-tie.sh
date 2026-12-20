#!/usr/bin/env bash
# Compare two counter-enabled BLAMM builds using a six-base motif.
set -euo pipefail
if (( $# != 2 )); then
    echo "Usage: $0 COUNTER_BINARY DIAGNOSTIC_BINARY" >&2
    exit 2
fi
branch=$(realpath "$1")
diagnostic=$(realpath "$2")
work=$(mktemp -d /tmp/blamm-loss-tie.XXXXXX)
echo "Results in $work"
cd "$work"
unset BLAMM_CUDA_BACKEND BLAMM_CUDA_FAST_COUNT
export BLAMM_CUDA_WORKERS=1 OMP_PROC_BIND=FALSE
printf '>s\n' >tie.fa
for ((i = 0; i < 100; ++i)); do printf 'AAAAAACCCCCCGGGGGGTTTTTT'; done >>tie.fa
printf '\n' >>tie.fa
cat >tie.jaspar <<'MOTIF'
>best
A [ 10 10 10 10 10 10 ]
C [ 0 0 0 0 0 0 ]
G [ 0 0 0 0 0 0 ]
T [ 0 0 0 0 0 0 ]
MOTIF
printf 'MATRIX_S_W 15\nMATRIX_S_H_GPU 128\n' >settings.cfg
args=(-t 2 -rc --count -pt 0.000244140625 tie.jaspar tie.fa)
"$branch" scan "${args[@]}" >cpu.log 2>&1
cp counts.tsv cpu.tsv
cp PWMthresholds.txt cpu.thresholds
awk 'NR == 2 && $3 == 100 && $4 == 100 && $5 == 200 {ok=1} END {exit !ok}' cpu.tsv

check_build() {
    local label=$1 binary=$2 expected=$3 backend log
    for backend in fp16 int8; do
        log="$label-$backend.log"
        BLAMM_CUDA_BACKEND=$backend "$binary" scan -c "${args[@]}" >"$log" 2>&1
        cmp cpu.tsv counts.tsv
        cmp cpu.thresholds PWMthresholds.txt
        grep -E 'CANDIDATES|Counted ' "$log" | sed "s/^/$label $backend /"
        grep -qx "CANDIDATES $expected" "$log"
    done
}
check_build branch "$branch" 598
check_build diagnostic "$diagnostic" 200
