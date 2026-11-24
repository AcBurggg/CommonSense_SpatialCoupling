#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# one-way on real keys, the stored batch (real_keys.jsonl): parts 0 to 7 of the fifty-day Ethereum pair at
# 1.03 times the limit, first with the newer snapshot's part as B (2.29M entries, 132,000 to find, n/d = 17),
# then with the older one's (2.20M entries, 44,000 to find, n/d = 50). Needs the part files of
# ../../twoway/fpdf/runs/eth_go_50d.sh in $HOME/eth_parts_50d (or PARTS=<folder>).
D=$STUDY/oneway/irr
PARTS=${PARTS:-$HOME/eth_parts_50d}
bash $D/runs/real1.sh real_keys.jsonl $PARTS 0 7 b "1.03"
bash $D/runs/real1.sh real_keys.jsonl $PARTS 0 7 a "1.03"
echo REAL2_DONE
