#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# Ethereum shape at 1/100 scale, mix EH (no weight-2 columns), damping 0.5, one trial at a time on all cores.
#   eth6.sh "<eta:seed:trials> ..." [mix-name]
D=$STUDY/twoway/fpdf
MIXN=${2:-EH}
for spec in $1; do
  IFS=: read E SEED TR <<< "$spec"
  bash $D/runs/eth4.sh $MIXN $E $SEED $TR 1 damp=0.5 omp=6
done
echo ETH6_DONE
