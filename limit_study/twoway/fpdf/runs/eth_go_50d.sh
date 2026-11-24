#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# FP-DF on the paper's fifty-day Ethereum pair (snapshots 22020359 and 22399992: 280,973,271 vs 292,222,757
# entries, 5,636,348 and 16,885,834 of them unique).
#   SRC=<folder with the two snapshot files> bash eth_go_50d.sh [eta0=1.10] [margin=0.01] [jobs=2] [omp=6] [extra key=value ...]
# Alice (sends message 1) = 22020359, the snapshot with fewer unique elements. Same steps as eth_go.sh; the
# differences from the one-day pair (NOTES.md, "Real data: the paper's fifty-day pair"):
#   kd0      the message-1 mix N3, designed for this shape without weight-2 columns (design value 1.036)
#   repair   one fingerprint in a hundred differs here, so three unique elements land on one fingerprint a few
#            times per part; the repair pass settles those
#   giveup   two of Alice's unique elements share an empty fingerprint about 54 times per part, so the first BP
#            run always ends on a plateau and the second Gray bits have to be added; 30 iterations on the
#            plateau are enough to see it
#   margin   a part has 44,000 and 132,000 unique elements, so its sizes vary by well under 1 %
# Results: runs/eth_50d.jsonl (one line per part), sizes of the parts in runs/eth_50d_parts.txt.
D=$STUDY/twoway/fpdf
N3="3:0.6791,8:0.1124,12:0.1293,30:0.0279,40:0.0313,100:0.0128,150:0.0073"
export SRC=${SRC:?set SRC to the folder that holds the two snapshot files}
export ALICE=$SRC/state-22020359-sha256-sorted.txt BOB=$SRC/state-22399992-sha256-sorted.txt
export PARTS=${PARTS:-$HOME/eth_parts_50d} NAME=eth_50d
E=${1:-1.10}; MARGIN=${2:-0.01}; JOBS=${3:-2}; OMP=${4:-6}
shift $(( $# < 4 ? $# : 4 ))
bash $D/runs/eth_go.sh $E $MARGIN $JOBS $OMP kd0=$N3 repair=1 giveup=30 "$@"
