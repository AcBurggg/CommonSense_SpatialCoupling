#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive/firstmsg
for s in 7 13 424242; do bash $D/runs/final2.sh $s; done > $D/runs/finals2.log 2>&1
OUT=$D/runs/sweep.jsonl bash -c "sed 's|export OUT=\$D/runs/results.jsonl|export OUT=\$D/runs/sweep.jsonl|' $D/runs/final2.sh > /tmp/cs_fm_final2_s1.sh; bash /tmp/cs_fm_final2_s1.sh 1" >> $D/runs/finals2.log 2>&1
echo finished >> $D/runs/finals2.log
