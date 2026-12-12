#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# sweepk.sh <tagprefix> <threads> "k:ratio k:ratio ..." [extra args]  (seed 1, sym, trials 8) -> sweep.jsonl
D=$STUDY/twoway/archive/firstmsg
export OUT=${OUT:-$D/runs/sweep.jsonl}
pre=$1; th=$2; pts=$3; shift 3
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
CASE=${CASE:-sym}
if [ "$CASE" = sym ]; then SZ="dA=1000 dB=1000"; else SZ="dA=200 dB=2000 max_rounds=40"; fi
for p in $pts; do
  k=${p%%:*}; r=${p##*:}
  bash $D/runs/run.sh ${pre}_${CASE}_k${k}_r${r} firstmsg n=100000 $SZ k=$k trials=${TRIALS:-8} threads=$th seed=${SEED:-1} matrix=uniform ratio=$r $STK "$@" > /dev/null
  echo "done $p"
done
