#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# final2.sh <seed>: firstmsg with Bob-side element-BP plane-2 priors (sw_bp=2) at k=4 -> results.jsonl
D=$STUDY/twoway/archive/firstmsg
export OUT=$D/runs/results.jsonl
seed=$1
S="n=100000 dA=1000 dB=1000 trials=8 threads=3 seed=$seed matrix=uniform"
A="n=100000 dA=200 dB=2000 trials=8 threads=3 seed=$seed matrix=uniform max_rounds=40"
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
BTW="decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
BP4="sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3"
r() { bash $D/runs/run.sh "$@" > /dev/null; echo "seed $seed $1 done"; }
r sym_bp_k4_r6.0    firstmsg $S k=4 ratio=6.0 $STK $BTW $BP4 sw_alpha2=1.0 trace=1
r asym_bp_k4_r5.5   firstmsg $A k=4 ratio=5.5 $STK $BTW $BP4 sw_alpha2=0.8 trace=1
r sym_bp_k4_r5.5    firstmsg $S k=4 ratio=5.5 $STK $BTW $BP4 sw_alpha2=1.1 trace=1
r asym_bp_k4_r5.0   firstmsg $A k=4 ratio=5.0 $STK $BTW $BP4 sw_alpha2=0.9 trace=1
r asym_bp_k4_r4.5   firstmsg $A k=4 ratio=4.5 $STK $BTW $BP4 sw_alpha2=1.1 trace=1
