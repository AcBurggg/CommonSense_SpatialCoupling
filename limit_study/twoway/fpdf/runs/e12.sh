#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the more-than-proportional catch-up (top_slope=1, top_dead=0.05, now the default) on the two bad cases:
# trial 41 of the estimate batch (seed 54), and systematic estimates 20 % / 10 % too low (compare e11)
D=$STUDY/twoway/fpdf
bash $D/runs/build.sh || exit 1
KS="2:0.1022,3:0.3345,5:0.2211,6:0.0878,8:0.0647,12:0.0470,16:0.0297,20:0.0550,30:0.0579"
A="kd0=$KS threads=1 iters=400 n=100000 a=1000 b=1000 c=6 eta0=1.15 seed=54 est_sigma=0.1 margin=0.05 topup_max=6 trials=1 skip=41 stage=1 verbose=2"
echo "== trial 41"
/tmp/cs/fpdf/fpdf $A 2>&1 >/dev/null | grep -E "re-estimate|attempt|^t0" | cut -c1-200
A="kd0=$KS threads=3 iters=400 n=100000 a=1000 b=1000 c=6 eta0=1.15 seed=91 topup_max=6 trials=12 stage=1 verbose=1"
for E in 0.80 0.90; do
  echo "== est_a = est_b = $E"
  /tmp/cs/fpdf/fpdf $A est_a=$E est_b=$E 2>&1 >/dev/null | grep -E "^t[0-9]+ " | sed -E 's/ l2=.*top=/ top=/; s/ namb=.*KB=/ KB=/; s/\| m2.*//' | cut -c1-150
done
echo E12_DONE
