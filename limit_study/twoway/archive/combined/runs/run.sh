#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# usage: [OUT=file] run.sh <tag> <binary: combined|costlayer|jointdec|bidir> args...
# appends one JSON line (with tag, binary and exact args) to $OUT and echoes it
D=$STUDY/twoway/archive/combined
OUT=${OUT:-$D/runs/explore.jsonl}
tag=$1; bin=$2; shift 2
out=$(/tmp/cs/$bin/sim "$@")
line=$(echo "$out" | sed "s/^{/{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",/")
echo "$line" >> "$OUT"
echo "$line"
