#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# Uniform (uncoupled) BP thresholds by population-dynamics DE, all (q,k) at nd=101 (and nd=21).
# 3 parallel single-threaded jobs. Bisection bracket [r_count, 3*r_count] from raw/bounds.txt.
# usage: bash run_uniform.sh OUTFILE N ND "QLIST" "KLIST"
cd $STUDY/oneway/theory/runs
OUT=${1:-../raw/uniform_nd101.jsonl}; N=${2:-50000}; ND=${3:-101}; QL=${4:-"2 3 4 5 8 0"}; KL=${5:-"3 4 5 6 7 8 9 10 11 12"}; P=${6:-3}
bash de.sh mode=unit q=2 >/dev/null
for q in $QL; do for k in $KL; do
  rc=$(awk -v nd=$ND -v q=$q -v k=$k '$1==nd && $2==q && $3==k {print $5}' ../raw/bounds.txt)
  lo=$(awk -v a=$rc 'BEGIN{print a*0.98}'); hi=$(awk -v a=$rc 'BEGIN{print a*3.2}'); tol=$(awk -v a=$rc 'BEGIN{print a*0.004}')
  echo "mode=thr q=$q k=$k nd=$ND lo=$lo hi=$hi tol=$tol N=$N iters=2000 stall=300"
done; done | xargs -P $P -I{} bash -c 'S=$(date +%s); R=$(bash de.sh {}); echo "${R%\}},\"secs\":$(( $(date +%s)-S ))}"' >> $OUT
echo DONE
