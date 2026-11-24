#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# usage: [OUT=file] run.sh <tag> args...   appends one JSON line (tagged, with args) to $OUT
# (first written for a copy of this folder in ~/costlayer; since 2026-11-23 it runs from the repository)
D=$STUDY/twoway/archive/costlayer
B=/tmp/cs/costlayer
mkdir -p $B
[ -x $B/sim ] || g++ -O3 -march=native -std=c++17 -o $B/sim $D/sim.cpp -lpthread || exit 1
OUT=${OUT:-$D/runs/results.jsonl}
tag=$1; shift
out=$($B/sim "$@")
echo "$out" | sed "s/^{/{\"tag\":\"$tag\",\"args\":\"$*\",/" >> "$OUT"
echo "$out" | sed "s/^{/{\"tag\":\"$tag\",/"
