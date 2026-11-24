#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# usage: [OUT=file] run.sh <tag> <binary: r1sw|combined_bt> args...
# appends one JSON line (with tag, binary and exact args) to $OUT (default explore.jsonl) and echoes it
D=$STUDY/twoway/archive/r1sw
OUT=${OUT:-$D/runs/explore.jsonl}
tag=$1; bin=$2; shift 2
[ -x /tmp/cs/$bin/sim ] || flock /tmp/cs_build_r1sw.lock bash $D/runs/build.sh check >/dev/null
out=$(/tmp/cs/$bin/sim "$@")
line=$(echo "$out" | sed "s/^{/{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",/")
echo "$line" >> "$OUT"
echo "$line"
