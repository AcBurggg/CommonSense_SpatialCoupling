#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive/cf
bash $D/runs/hl_all2.sh; bash $D/runs/c2.sh; bash $D/runs/old.sh
