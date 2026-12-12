#!/usr/bin/env bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# usage: bash run.sh OUT.jsonl "common args" "variant args 1" "variant args 2" ...
# Builds nothing; expects /tmp/cs/protocol/sim (see NOTES.md). Appends JSON lines to OUT.
D=$STUDY/twoway/archive/protocol
S=/tmp/cs/protocol/sim
OUT=$1; shift
COMMON=$1; shift
for V in "$@"; do
  $S $COMMON $V | tee -a "$OUT" | python3 -u $D/summ.py
done
