#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# final.sh <seed> [sym|asym|all]: evaluation runs (trials=8) on the firstmsg binary -> results.jsonl
D=$STUDY/twoway/archive/firstmsg
export OUT=$D/runs/results.jsonl
seed=$1; what=${2:-all}
S="n=100000 dA=1000 dB=1000 trials=8 threads=3 seed=$seed matrix=uniform"
A="n=100000 dA=200 dB=2000 trials=8 threads=3 seed=$seed matrix=uniform max_rounds=40"
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
BTW="decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
NSW="sw_f2=0.45 sw_fh=0.05 sw_dmax=20 sw_alpha=1.06 sw_alpha2=1.3 sw_f2b=0.4 sw_fhb=0.1 sw_dmax2=10"   # tuned at k=5 ratio 5 (seed 1)
N4="sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_alpha2=1.3 sw_dv2=4 sw_f2b=0.2 sw_fhb=0"            # tuned at k=4 ratio 6 (seed 1)
r() { bash $D/runs/run.sh "$@" > /dev/null; echo "seed $seed $1 done"; }
if [ "$what" = all ] || [ "$what" = sym ]; then
  r sym_cbt_k5_r5.0      firstmsg $S k=5 ratio=5.0 $STK $BTW trace=1
  r sym_n4_k4_r6.0       firstmsg $S k=4 ratio=6.0 $STK $BTW $N4 trace=1
  r sym_n4_k4_r5.5       firstmsg $S k=4 ratio=5.5 $STK $BTW $N4 trace=1
  r sym_newsw_k5_r5.0    firstmsg $S k=5 ratio=5.0 $STK $BTW $NSW trace=1
  r sym_base_k4_r6.0     firstmsg $S k=4 ratio=6.0 $STK $BTW trace=1
fi
if [ "$what" = all ] || [ "$what" = asym ]; then
  r asym_cbt_k5_r4.5     firstmsg $A k=5 ratio=4.5 $STK $BTW trace=1
  r asym_n4_k4_r5.5      firstmsg $A k=4 ratio=5.5 $STK $BTW $N4 trace=1
  r asym_n4_k4_r5.0      firstmsg $A k=4 ratio=5.0 $STK $BTW $N4 trace=1
  r asym_n4_k4_r4.5      firstmsg $A k=4 ratio=4.5 $STK $BTW $N4 trace=1
fi
