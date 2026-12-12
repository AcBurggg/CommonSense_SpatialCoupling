#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive/later
bash $D/runs/build.sh >/dev/null
for a in "later_temp=0.5" "later_temp=1.5" "later_temp=1.0001 later_shift=-1" "later_temp=1.0001 later_shift=1" "later_pc=0.99 later_pm=0.9"; do
  echo "== $a"
  BUILD=check V=1 T=2 bash $D/runs/diag.sh later_diag=1 $a 2>&1 | grep "msg 2 Alice"
done
