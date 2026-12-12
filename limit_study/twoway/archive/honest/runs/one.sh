#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# one.sh TAG CASE(SYM|ASY|CBT|NONE) args...  -> appends to $H/tune.jsonl, prints summary
source $STUDY/twoway/archive/honest/runs/env.sh
tag=$1; c=$2; shift 2
case $c in SYM) base=$SYM;; ASY) base=$ASY;; CBT) base=$CBT;; *) base="";; esac
F=${OUTF:-$H/runs/tune.jsonl}
r=$($B $base "$@" 2>${ERRF:-/dev/null} | tail -1)
echo "{\"tag\":\"$tag\",\"bin\":\"honest\",\"args\":\"$base $*\",\"res\":$r}" >> $F
python3 $H/summ.py <(echo "{\"tag\":\"$tag\",\"args\":\"\",\"res\":$r}")
