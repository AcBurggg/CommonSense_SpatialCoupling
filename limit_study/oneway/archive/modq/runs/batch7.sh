#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
cd $STUDY/oneway/archive/modq/runs || exit 1
# (was started while an earlier batch was still running and waited for it; the wait is removed)
OUT=paper_confirm777.jsonl TRIALS=8 SEED=777 bash paper.sh "modq=4 k=8 matrix=sc wfrac=0.05 ratio=5.0 qclasses=0.4:2,0.9:3"
S="modq=4 k=8 matrix=sc wfrac=0.1"
bash small.sh "$S ratio=5.8" "$S ratio=5.6" "$S ratio=5.4" "$S ratio=5.6 qclasses=0.4:2,0.9:3" "$S ratio=5.8 qclasses=0.4:2,0.9:3"   "modq=3 k=8 matrix=sc wfrac=0.1 ratio=7.4" "modq=3 k=8 matrix=sc wfrac=0.1 ratio=7.2"   "modq=2 k=8 matrix=sc wfrac=0.1 ratio=12" "modq=2 k=8 matrix=sc wfrac=0.1 ratio=11.5"   "modq=5 k=8 matrix=sc wfrac=0.1 ratio=5.2" "modq=4 k=8 matrix=uniform ratio=7.0"
OUT=small_dsens.jsonl bash small.sh "$S ratio=5.8 dcheck=0" "$S ratio=5.8 dcheck=0 dscale=0.97" "$S ratio=5.8 dcheck=0 dscale=1.03"   "$S ratio=5.8 dcheck=0 dscale=0.9" "$S ratio=5.8 dcheck=0 dscale=1.1" "$S ratio=5.8 dcheck=0 dest=1"
echo BATCH7_DONE
