#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# tuning on seed 2 (8 trials) around the q=4 threshold
cd $STUDY/oneway/archive/modq/runs || exit 1
Q="qclasses=0.4:2,0.9:3"
OUT=paper_tune2.jsonl TRIALS=8 SEED=2 bash paper.sh "modq=4 k=8 matrix=sc wfrac=0.05 ratio=4.9 $Q" "modq=4 k=8 matrix=sc wfrac=0.08 ratio=4.9 $Q" "modq=4 k=8 matrix=sc wfrac=0.05 ratio=5.0 $Q"
