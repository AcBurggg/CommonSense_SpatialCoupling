#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
cd $STUDY/oneway/archive/modq/runs || exit 1
bash paper.sh "modq=4 k=8 matrix=sc wfrac=0.05 ratio=4.8 qclasses=0.15:1,0.6:2,1.2:3" "modq=4 k=8 matrix=sc wfrac=0.05 ratio=4.8 qclasses=0.6:2,1.2:3"
OUT=paper_confirm777.jsonl TRIALS=8 SEED=777 bash paper.sh "modq=4 k=8 matrix=sc wfrac=0.05 ratio=4.8"
