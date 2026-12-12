#!/bin/bash
# Usage: bash run.sh OUTFILE key=value ...   (rebuilds the binary if WSL wiped /tmp)
D="$(cd "$(dirname "$0")" && pwd)"
OUT="$1"; shift
[ -x /tmp/cs/backtrack/sim ] || bash "$D/build.sh"
/tmp/cs/backtrack/sim "$@" | tee -a "$D/$OUT"
