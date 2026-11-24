#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive/r1sw
bash $D/runs/build.sh >/dev/null || exit 1
bash $D/runs/repro_check.sh > /dev/null 2>&1
for s in 7 13 424242; do bash $D/runs/final.sh $s "r1clip=1" "r1clip=1" all; done
echo ALL FINAL DONE >> $D/runs/final.log
