#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# usage: run.sh TAG SEED key=value ...   -> appends one JSON line to $OUT (default results.jsonl)
T=$STUDY/twoway/archive/tune
B=/tmp/cs/tune
OUT=${OUT:-$T/runs/results.jsonl}
mkdir -p $B
[ -x $B/sim ] || g++ -O3 -march=native -std=c++17 -o $B/sim $T/../round3/sim.cpp -lpthread
tag=$1; seed=$2; shift 2
r=$($B/sim threads=${THREADS:-4} seed=$seed "$@" 2>/dev/null | tail -1)
[ -z "$r" ] && r='{"error":1}'
echo "{\"tag\":\"$tag\",\"seed\":$seed,\"args\":\"$*\",\"res\":$r}" >> $OUT
echo "$tag $seed done"
