#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# FP-DF on a pair of the paper's Ethereum snapshots; by default the one-day pair (Table 1: 291,992,904 vs
# 292,222,740 entries).
#   eth_go.sh [eta0=1.10] [margin=0.04] [jobs=2] [omp=3] [extra key=value for every part ...]
# Alice (sends message 1) = the snapshot with fewer unique elements: 22392874 for the one-day pair; Bob = 22399992.
# Another pair: ALICE=<file> BOB=<file> PARTS=<folder for its parts> NAME=<name of the run> (see eth_go_50d.sh).
# 1. split both files into 128 parts by the top 7 bits of the key (once; ~2.3 GB in $PARTS in WSL)
# 2. run every part (resumable); one result file per part in twoway/fpdf/$NAME/ (a working folder, not in git)
# 3. totals: eth_agg.py; the parts are then written into one file, runs/$NAME.jsonl (sizes: runs/${NAME}_parts.txt)
D=$STUDY/twoway/fpdf
SRC=${SRC:?set SRC to the folder that holds the two snapshot files}
ALICE=${ALICE:-$SRC/state-22392874-sha256-sorted.txt}
BOB=${BOB:-$SRC/state-22399992-sha256-sorted.txt}
PARTS=${PARTS:-$HOME/eth_parts}
NAME=${NAME:-eth_real}
OUT=$D/$NAME
E=${1:-1.10}; MARGIN=${2:-0.04}; JOBS=${3:-2}; OMP=${4:-3}
shift $(( $# < 4 ? $# : 4 ))
for f in $ALICE $BOB; do [ -f $f ] || { echo "missing $f"; exit 1; }; done
mkdir -p /tmp/cs/fpdf $PARTS $OUT
if ! grep -q "^# total" $PARTS/summary.txt 2>/dev/null; then
  g++ -O2 -std=c++17 -Wall -o /tmp/cs/fpdf/eth_split $D/eth_split.cpp || exit 1
  echo "splitting ($(date +%T))"
  /tmp/cs/fpdf/eth_split $ALICE $BOB $PARTS bits=7 2> $OUT/split.log || { tail -3 $OUT/split.log; exit 1; }
  tail -1 $OUT/split.log
  echo "split done ($(date +%T))"
fi
cp $PARTS/summary.txt $OUT/summary.txt
bash $D/runs/eth_real.sh $PARTS $OUT $E $JOBS $OMP margin=$MARGIN "$@"
python3 $D/eth_agg.py $PARTS $OUT
python3 $D/eth_agg.py merge $OUT $D/runs/$NAME.jsonl && cp $OUT/summary.txt $D/runs/${NAME}_parts.txt
echo ETH_GO_DONE
