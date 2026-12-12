#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# generic runner: run.sh <outfile> <args...>   (appends one JSON line per configuration)
D=$STUDY/twoway/fpdf
bash $D/runs/build.sh || exit 1
OUT=$1; shift
KS="2:0.1022,3:0.3345,5:0.2211,6:0.0878,8:0.0647,12:0.0470,16:0.0297,20:0.0550,30:0.0579"
/tmp/cs/fpdf/fpdf kd0=$KS threads=${THREADS:-3} iters=400 "$@" >> $D/runs/$OUT
echo "done $@"
