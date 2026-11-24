#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# usage: vrun.sh BIN TAG SEED key=value ... -> appends one JSON line to $OUT
V=$STUDY/twoway/archive/tune/verify
OUT=${OUT:-$V/results.jsonl}
bin=$1; tag=$2; seed=$3; shift 3
r=$($bin threads=4 seed=$seed "$@" 2>/dev/null | tail -1)
[ -z "$r" ] && r='{"error":1}'
echo "{\"tag\":\"$tag\",\"seed\":$seed,\"args\":\"$*\",\"res\":$r}" >> $OUT
echo "$tag $seed done $(date +%T)"
