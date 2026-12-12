#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# one-way on real keys at a second ratio: the eight parts and both sides of real2.sh, at 1.02 times the limit.
# Four chains side by side (about 1 GB each); each writes its own file first, so that lines cannot mix.
# Output: appended to real_keys.jsonl
D=$STUDY/oneway/irr
PARTS=${PARTS:-$HOME/eth_parts_50d}
( bash $D/runs/real1.sh real_keys_1.tmp $PARTS 0 3 b "1.02" ) &
( bash $D/runs/real1.sh real_keys_2.tmp $PARTS 4 7 b "1.02" ) &
( bash $D/runs/real1.sh real_keys_3.tmp $PARTS 0 3 a "1.02" ) &
( bash $D/runs/real1.sh real_keys_4.tmp $PARTS 4 7 a "1.02" ) &
wait
for i in 1 2 3 4; do cat $D/runs/real_keys_$i.tmp >> $D/runs/real_keys.jsonl; rm -f $D/runs/real_keys_$i.tmp; done
echo REAL3_DONE
