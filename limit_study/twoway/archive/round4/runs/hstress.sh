#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# honest-accounting small-scale stress of the stacked points (seeds 5/6 x 64)
R=$STUDY/twoway/archive/round4
source $R/runs/env.sh
bash $R/runs/stress.sh sym hst_sym bt_warm=0 float_prior=0.5 ratio=6.125 $HSYM
bash $R/runs/stress.sh asym hst_asy_mix kdist=4:0.5,5:0.5 bt_warm=1 ratio=4.5 sw_alpha=1.09 sw_alpha2=0.9 $HASY est_margin=1.0 abort_ratio=3.75
bash $R/runs/stress.sh asym hst_asy bt_warm=1 ratio=5.25 sw_alpha2=0.85 $HASY est_margin=1.075
echo HSTRESS_DONE
