#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# runner for the Ethereum-shape batches: ethrun.sh <out.jsonl> <args...>
# like run.sh, but verbose=1 (one line per trial) goes to <out>.err so that a slow batch can be watched
D=$STUDY/twoway/fpdf
bash $D/runs/build.sh || exit 1
OUT=$1; shift
echo "# $@" >> $D/runs/${OUT%.jsonl}.err
/tmp/cs/fpdf/fpdf threads=${THREADS:-6} iters=${ITERS:-200} verbose=1 "$@" >> $D/runs/$OUT 2>> $D/runs/${OUT%.jsonl}.err
echo "done $@"
