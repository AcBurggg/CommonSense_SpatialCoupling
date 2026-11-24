#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# stress gates (seeds 5/6 x 64) and finals (seeds 7/13/424242 x 8) for the stacked round4 points
R=$STUDY/twoway/archive/round4
source $R/runs/env.sh
BT="bt_warm=0 float_prior=0.5"
# The st_asy_mix and h_st_asy_mix rows stored in final.jsonl were run with
#   MIXPT="kdist=4:0.5,5:0.5 bt_warm=1 ratio=4.5 sw_alpha=1.09 sw_alpha2=0.9"  HMIX="est_margin=1.0 abort_ratio=3.75"
# given on the command line; the defaults below are the values before that last tuning step.
MIXPT="${MIXPT:-kdist=4:0.5,5:0.5 bt_warm=1 ratio=4.5 sw_alpha2=0.8}"
STSYM="$BT ratio=6.125"
STFAST="$BT ratio=6.25 sa_float=0 sw_alpha=1.09 sw_alpha2=1.05"
STASY="bt_warm=1 ratio=5.25 sw_alpha2=0.85"
# stress
bash $R/runs/stress.sh sym st_r3sym bt_warm=1 ratio=6.0
bash $R/runs/stress.sh sym st_sym $STSYM
bash $R/runs/stress.sh sym st_sym_fast $STFAST
bash $R/runs/stress.sh asym st_r3asy bt_warm=1 ratio=5.5 sw_alpha2=0.8
bash $R/runs/stress.sh asym st_asy $STASY
bash $R/runs/stress.sh asym st_asy_mix $MIXPT
# finals, flattering accounting
bash $R/runs/final.sh r3_sym sym bt_warm=1 ratio=6.0
bash $R/runs/final.sh r3_asy asym bt_warm=1 ratio=5.5 sw_alpha2=0.8
bash $R/runs/final.sh st_sym sym $STSYM
bash $R/runs/final.sh st_sym_fast sym $STFAST
bash $R/runs/final.sh st_asy asym $STASY
bash $R/runs/final.sh st_asy_mix asym $MIXPT
bash $R/runs/final.sh ref_bt_sym sym $BT ratio=6.0
# finals, honest accounting (estimator settings: honest/ HSYM; asym margin re-tuned on seed 1)
bash $R/runs/final.sh h_st_sym sym $STSYM $HSYM
bash $R/runs/final.sh h_st_asy asym $STASY $HASY est_margin=1.075
bash $R/runs/final.sh h_st_asy_mix asym $MIXPT $HASY ${HMIX:-}
bash $R/runs/final.sh o_st_sym sym $STSYM honest=1 est=0
bash $R/runs/final.sh o_st_asy asym $STASY honest=1 est=0
echo CHAIN3_DONE
