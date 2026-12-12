#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# usage: run.sh OUTFILE TAG BIN key=value ...   (BIN = sim (this directory) | r3 (round3/sim.cpp))
# Appends {"tag","bin","args","res"} to OUTFILE (under limit_study/twoway/archive/irregular/) and prints a summary.
T=$STUDY/twoway/archive
B=/tmp/cs/irregular
OUT=$T/irregular/runs/$1; tag=$2; bin=$3; shift 3
{ [ -x $B/sim ] && [ -x $B/r3 ]; } || bash $T/irregular/runs/build.sh > /dev/null
r=$($B/$bin "$@" 2>/dev/null | tail -1)
[ -z "$r" ] && r='{"error":1}'
echo "{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",\"res\":$r}" >> $OUT
echo "{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",\"res\":$r}" | python3 $T/irregular/summ.py -
