#!/bin/zsh
# usage: run_gpu_bench.sh <file> <B> <method...>   (prefix a method with "1t:" to force OPENBLAS_NUM_THREADS=1)
f=$1; B=$2; shift 2
for m in "$@"; do
  env=""; mm=$m
  if [[ $m == 1t:* ]]; then env="OPENBLAS_NUM_THREADS=1"; mm=${m#1t:}; fi
  out=$(env $env python3 prefetchr/inst/bench/memmon.py /usr/bin/time -l Rscript prefetchr/inst/bench/bench_gpu.R $f $mm $B 2>&1)
  res=$(echo "$out" | grep '^RESULT' | sed 's/^RESULT,//')
  real=$(echo "$out" | awk '/ real /{print $1}'); user=$(echo "$out" | awk '/ real /{print $3}'); sys=$(echo "$out" | awk '/ real /{print $5}')
  peak=$(echo "$out" | awk '/TREE_PEAK_GB/{print $2}')
  echo "$res,${env:-blas_default},$real,$user,$sys,$peak" | tee -a gpu_results.csv
  echo "$out" | grep -E "prefetchr GPU|<pf_plan>|錯誤|Error" | head -3 | sed 's/^/    /'
done
