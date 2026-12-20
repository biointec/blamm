#!/usr/bin/env bash
set -eo pipefail
source env.sh
root=$PWD
ref=$1
shift
for name in "$@"; do
  d="$root/$ref-$name"
  mkdir "$d"
  (
    cd "$d"
    export TRIAL="$name"
    binary="$root/qbench"
    if [[ $name == sm80* ]]; then binary="$root/sm80"; fi
    echo "$name $ref $(date -u)"
    /usr/bin/time -f '%e %U %S %M' -o usage "$binary" scan -t 6 -c -rc -pt 1e-4 --count -o hits.tsv "$data/core.jaspar" "$data/$ref.fa" >log 2>&1
    cat usage
    awk -F '\t' -v ref="$ref" '
      $1=="H100" && $2=="branch" && $3==ref && $4=="fp16" && $7==3 && $8==1 {
        print $14 "  PWMthresholds.txt"
        print $15 "  hits.tsv"
      }' "$reference" | sha256sum -c -
    grep -E 'Counted |CANDIDATES|scan worker' log | cut -c1-120
  )
done
