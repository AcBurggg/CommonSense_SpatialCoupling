#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Final runs for one seed: final.sh <seed> <sym ratio> <asym ratio> [what]. trials=8 -> results.jsonl
D=$STUDY/twoway/archive/combined_bt
export OUT=$D/runs/results.jsonl
seed=$1; RS=$2; RA=$3; what=${4:-all}
S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=6 seed=$seed matrix=uniform"
A="n=100000 dA=200 dB=2000 k=5 trials=8 threads=6 seed=$seed matrix=uniform max_rounds=40"
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
BT="decoder=bt bt_mode=2 sa_float=1"
BTW="decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
r() { bash $D/runs/run.sh "$@" > /dev/null; }
if [ "$what" = all ] || [ "$what" = sym ]; then
  r sym_combined   combined    $S ratio=7.5 $STK decoder=jd trace=1
  r sym_bt         combined_bt $S ratio=$RS $STK $BT trace=1
  r sym_bt_nofloat combined_bt $S ratio=$RS $STK decoder=bt bt_mode=2 trace=1
fi
if [ "$what" = symp ]; then
  r sym_btp${TAGX:-}        combined_bt $S ratio=$RS $STK $BTW trace=1
fi
if [ "$what" = all ] || [ "$what" = asym ]; then
  r asym_combined  combined    $A ratio=5.0 $STK decoder=jd trace=1
  r asym_btp       combined_bt $A ratio=$RA $STK $BTW trace=1
fi
if [ "$what" = asymp ]; then
  r asym_btp       combined_bt $A ratio=$RA $STK $BTW trace=1
fi
echo "seed $seed $what done"
