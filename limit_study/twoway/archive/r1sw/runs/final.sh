#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Final runs for one seed: final.sh <seed> "<extra r1sw flags sym>" "<extra flags asym>" [what]
# writes results.jsonl (ref = combined_bt binary, repro = r1sw binary with new flags off, new = r1sw + flags)
D=$STUDY/twoway/archive/r1sw
export OUT=$D/runs/results.jsonl
seed=$1; XS=$2; XA=$3; what=${4:-all}
bash $D/runs/build.sh check >/dev/null || exit 1
S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=4 seed=$seed matrix=uniform ratio=5.0"
A="n=100000 dA=200 dB=2000 k=5 trials=8 threads=4 seed=$seed matrix=uniform ratio=4.5 max_rounds=40"
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
r() { bash $D/runs/run.sh "$@" | python3 -I $D/show.py >> $D/runs/final.log; }
if [ "$what" = all ] || [ "$what" = sym ]; then
  r sym_ref   combined_bt $S $STK trace=1
  r sym_repro r1sw        $S $STK trace=1
  r sym_new   r1sw        $S $STK trace=1 $XS
fi
if [ "$what" = all ] || [ "$what" = asym ]; then
  r asym_ref   combined_bt $A $STK trace=1
  r asym_repro r1sw        $A $STK trace=1
  r asym_new   r1sw        $A $STK trace=1 $XA
fi
echo "seed $seed $what done" >> $D/runs/final.log
