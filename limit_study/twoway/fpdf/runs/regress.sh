#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# regress.sh -- checks that an edit to fpdf.cpp did not change any result.
#
#   bash regress.sh          run the fixed set below and compare with regress_expected.txt
#   bash regress.sh record   write regress_expected.txt (only after a change that is meant to change results)
#
# The set is small (about two minutes, one thread): the symmetric and the asymmetric case with the sizes
# known, sizes estimated, a smaller instance, too few rows (top-ups and failed runs), and the sparse Ethereum shape
# with damping. Timing fields are left out of the comparison; everything else has to match to the last
# digit, on the same machine and compiler.
D=$STUDY/twoway/fpdf
mkdir -p /tmp/cs/fpdf
g++ -O3 -march=native -ffast-math -std=c++17 -Wall -fopenmp -o /tmp/cs/fpdf/fpdf_regress $D/fpdf.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
F="/tmp/cs/fpdf/fpdf_regress threads=1"
# column-weight mixes: symmetric, asymmetric, Ethereum shape (as in run.sh, f3.sh, eth5.sh)
KS="2:0.1022,3:0.3345,5:0.2211,6:0.0878,8:0.0647,12:0.0470,16:0.0297,20:0.0550,30:0.0579"
KA="2:0.0989,3:0.4343,5:0.1188,6:0.1183,8:0.0392,12:0.0854,16:0.0342,20:0.0065,30:0.0606,50:0.0037,100:0.0002"
EH="3:0.4101,6:0.1505,8:0.2203,16:0.0484,20:0.1046,50:0.0613,100:0.0047"

NEW=$(mktemp)
{
  echo "# 1000 vs 1000, sizes known"
  $F iters=400 kd0=$KS n=100000 a=1000 b=1000 c=8 eta0=1.17 trials=3 seed=35 topup_max=6
  echo "# 200 vs 2000, sizes known"
  $F iters=400 kd0=$KA n=100000 a=200 b=2000 c=48 eta0=1.15 trials=1 seed=21 topup_max=6
  echo "# 1000 vs 1000, sizes estimated"
  $F iters=400 kd0=$KS n=100000 a=1000 b=1000 c=8 eta0=1.17 trials=3 seed=51 est_sigma=0.1 margin=0.10 topup_max=6
  echo "# fewer rows: top-ups"
  $F iters=200 giveup=60 kd0=$KS n=50000 a=500 b=500 c=8 eta0=1.12 trials=3 seed=73 topup_max=2
  echo "# too few rows on purpose, small instance: top-ups, and runs that fail and are flagged"
  $F iters=150 giveup=40 kd0=$KS n=20000 a=200 b=200 c=8 eta0=1.06 trials=4 seed=74 topup_max=2
  echo "# Ethereum shape (1/1000 of the one-day pair), damping"
  $F iters=200 kd0=$EH n=291653 a=340 b=570 c=8 eta0=1.15 trials=1 seed=111 topup_max=3 damp=0.5
} | sed -E 's/"[a-z_]*secs":(\[[^]]*\]|[0-9.eE+-]+),?//g' > $NEW

if [ "$1" = "record" ]; then
  cp $NEW $D/runs/regress_expected.txt
  echo "REGRESS_RECORDED $(grep -c . $NEW) lines"
elif diff $D/runs/regress_expected.txt $NEW > /dev/null; then
  echo "REGRESS_OK $(grep -c . $NEW) lines identical"
else
  echo "REGRESS_DIFF"
  diff $D/runs/regress_expected.txt $NEW | cut -c1-300 | head -20
fi
rm -f $NEW
