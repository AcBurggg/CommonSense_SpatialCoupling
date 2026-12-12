#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper-scale batch 3 (seed 53, 12 trials each): mix D re-check on a fresh seed, and the restarted-LP mixes E (thr 8.478) and F (thr 8.500)
D=$STUDY/oneway/irr
KDD="2:0.2092,3:0.2360,5:0.2755,6:0.0587,8:0.0426,12:0.0332,16:0.0180,20:0.0529,30:0.0664,50:0.0068,100:0.0008"
KDE="2:0.2076,3:0.2746,5:0.2001,6:0.0787,8:0.0576,12:0.0431,16:0.0231,20:0.0518,30:0.0529,50:0.0092,100:0.0014"
KDF="2:0.2082,3:0.2929,4:0.0191,5:0.1475,6:0.0771,8:0.0728,12:0.0603,16:0.0387,20:0.0207,30:0.0511,50:0.0116"
[ -x /tmp/cs/irr/osim ] || bash $D/runs/build.sh
run() { /tmp/cs/irr/osim n=1010000 d=10000 trials=12 threads=3 seed=53 iters=800 giveup=150 kdist=$1 ratio=$2 topup=0.02 >> $D/runs/p3.jsonl; echo "done $2"; }
run $KDD 8.8
run $KDE 8.75
run $KDE 8.7
run $KDF 8.75
run $KDE 8.65
echo BATCH3_DONE
