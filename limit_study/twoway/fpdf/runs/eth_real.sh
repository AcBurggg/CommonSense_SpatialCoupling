#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# FP-DF on real keys, part by part:
#   eth_real.sh <partsdir> <outdir> <eta0> [jobs] [omp] [extra key=value ...]
# <partsdir> is the output of eth_split (part_NNN.bin + summary.txt). Alice sizes every part from the totals
# divided by the number of parts: she does not know the sizes of one part. `jobs` parts run at a time, each
# with `omp` threads (default 2 x 3; a 1/128 part of the Ethereum pair needs about 5.5 GB).
# Resumable: parts with a result are skipped. Totals: python eth_agg.py <partsdir> <outdir>.
D=$STUDY/twoway/fpdf
bash $D/runs/build.sh || exit 1
PARTS=$1; OUT=$2; E=$3; JOBS=${4:-2}; OMP=${5:-3}
shift $(( $# < 5 ? $# : 5 ))
NP=$(ls $PARTS/part_*.bin | wc -l)
read TN TA TB < <(awk '/^# total/ {print $3, $4, $5}' $PARTS/summary.txt)
[ -z "$TB" ] && { echo "no totals in $PARTS/summary.txt"; exit 1; }
EA=$(awk -v t=$TA -v p=$NP 'BEGIN {printf "%.3f", t / p}')
EB=$(awk -v t=$TB -v p=$NP 'BEGIN {printf "%.3f", t / p}')
mkdir -p $OUT
echo "parts $NP, totals common $TN alice-only $TA bob-only $TB, estimate per part $EA / $EB, eta0 $E, $JOBS x omp $OMP $*"
ls $PARTS/part_*.bin | xargs -P $JOBS -I{} bash $D/runs/eth_part.sh {} $OUT $E $OMP $EA $EB "$@"
echo ETH_REAL_DONE
