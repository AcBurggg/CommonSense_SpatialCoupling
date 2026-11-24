#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# usage: run.sh TAG BIN key=value ...  BIN = irr | r3 ; appends JSON to verify/results.jsonl
V=$STUDY/twoway/archive/irregular/verify
B=/tmp/cs/irr_verify
tag=$1; bin=$2; shift 2
[ -x $B/$bin ] || bash $V/build.sh >/dev/null
r=$($B/$bin "$@" 2>/dev/null | tail -1)
[ -z "$r" ] && r='{"error":1}'
echo "{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",\"res\":$r}" >> $V/results.jsonl
echo "$tag $bin done: $(echo "$r" | head -c 300)"
