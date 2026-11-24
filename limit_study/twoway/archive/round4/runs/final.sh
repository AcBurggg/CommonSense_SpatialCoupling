#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# final.sh TAG sym|asym extra-args... : seeds 7 / 13 / 424242, trials=8 -> final.jsonl
source $STUDY/twoway/archive/round4/runs/env.sh
tag=$1; g=$2; shift 2
if [ $g = sym ]; then G="n=100000 dA=1000 dB=1000 $FM sw_alpha2=1.0"; else G="n=100000 dA=200 dB=2000 max_rounds=40 $FM"; fi
for s in 7 13 424242; do run final.jsonl $tag sim $G "$@" seed=$s trials=8; done
