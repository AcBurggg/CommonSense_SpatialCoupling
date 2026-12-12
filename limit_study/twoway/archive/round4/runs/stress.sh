#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# stress.sh sym|asym TAG extra-args... : small-scale stress, seeds 5 and 6, 64 trials each -> stress.jsonl
source $STUDY/twoway/archive/round4/runs/env.sh
g=$1; tag=$2; shift 2
if [ $g = sym ]; then G="$SSYM $FM sw_alpha2=1.0"; else G="$SASY $FM"; fi
for s in 5 6; do run stress.jsonl $tag sim $G "$@" seed=$s trials=64; done
