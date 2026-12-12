#!/bin/bash
# Frequent-part extension ablation sweep.
# Usage: ./run_sweep.sh <data file> <key length> <T> <mem bytes> <runs> <out.csv> [name]
# Configurations run sequentially so that throughput numbers are not disturbed.
set -e
cd "$(dirname "$0")"
F=$1; L=$2; T=$3; MEM=$4; RUNS=$5; OUT=$6; NAME=${7:-$(basename "$F")}
CXX=${CXX:-g++}
[ -x fp_ablation ] || $CXX -O3 -march=native -std=c++17 -w -I../src/include fp_ablation.cpp -o fp_ablation
run() { ./fp_ablation --file "$F" --keylen "$L" --T "$T" --mem "$MEM" --runs "$RUNS" --out "$OUT" "$@" 2>/dev/null; }

# reference: FP large enough that it never extends (setting of the main experiments)
run --tag ${NAME}:oracle --fp_frac 16
# R1.1: extension factor (copy-based for integer r, full rehash for r=1.5)
for g in 1.5 2 3 4; do run --tag ${NAME}:growth --fp_frac 0.0625 --growth $g; done
# R1.2: explicit eviction of the x smallest valid entries after each extension
for x in 0.25 0.5 0.75; do run --tag ${NAME}:evict --fp_frac 0.0625 --growth 2 --evict $x; done
# R1.2: delayed extension (target load), theta = fraction of full buckets that triggers extension
for t in 0.05 0.1 0.25 0.5; do run --tag ${NAME}:theta --fp_frac 0.0625 --growth 2 --theta $t; done
run --tag ${NAME}:noext --fp_frac 0.0625 --growth 2 --theta 2
# initial FP size
for fr in 0.015625 0.25 1; do run --tag ${NAME}:init --fp_frac $fr --growth 2; done
