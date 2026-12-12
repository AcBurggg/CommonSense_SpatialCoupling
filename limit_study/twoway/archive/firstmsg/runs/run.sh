#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# usage: [OUT=file] run.sh <tag> <binary: firstmsg|combined_bt> args...
# appends one JSON line (tag, binary, exact args) to $OUT (default results.jsonl) and echoes it
D=$STUDY/twoway/archive/firstmsg
OUT=${OUT:-$D/runs/results.jsonl}
tag=$1; bin=$2; shift 2
[ -x /tmp/cs/$bin/sim ] || flock /tmp/cs_fm_build.lock bash $D/runs/build.sh check >/dev/null
out=$(/tmp/cs/$bin/sim "$@")
line=$(echo "$out" | sed "s/^{/{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",/")
echo "$line" >> "$OUT"
echo "$line"
