#!/bin/zsh
# usage: run_bench.sh <file> <workload> <config...>  -> appends to bench_results.csv
f=$1; wl=$2; shift 2
for cfg in "$@"; do
  out=$(python3 prefetchr/inst/bench/memmon.py /usr/bin/time -l Rscript prefetchr/inst/bench/bench_one.R $f $wl $cfg 2>&1)
  res=$(echo "$out" | grep '^RESULT' | sed 's/^RESULT,//')
  real=$(echo "$out" | awk '/ real /{print $1}'); user=$(echo "$out" | awk '/ real /{print $3}'); sys=$(echo "$out" | awk '/ real /{print $5}')
  peak=$(echo "$out" | awk "/TREE_PEAK_GB/{print \$2}")
  echo "$res,$real,$user,$sys,$peak" | tee -a bench_results.csv
  echo "$out" | grep -A4 '<pf_plan>' | sed 's/^/    /'
  echo "$out" | grep -iE "error|錯誤" | head -3
done
