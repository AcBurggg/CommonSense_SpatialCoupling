#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# damped runs at 1/1000 scale: the two batches of eth3 (same seeds, eta 1.30) and lower overheads
D=$STUDY/twoway/fpdf
bash $D/runs/eth5.sh "1.30" "EA" 0.5 12 111
bash $D/runs/eth5.sh "1.30" "EC" 0.5 12 112
bash $D/runs/eth5.sh "1.20 1.15 1.10" "EA EC" 0.5 12 113
echo ETH5A_DONE
