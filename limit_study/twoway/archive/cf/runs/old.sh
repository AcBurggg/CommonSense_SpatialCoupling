#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# old (round4) protocol, honest accounting, at the intermediate ratio 500 vs 1500 and at 100 vs 1900.
# Binary: round4 sim built read-only by round4/build.sh into /tmp/cs/round4. Output only to cf/old.jsonl.
# Seeds 7011/7012 x 8 trials (fresh). Both the honest sym point and the honest asym-mix point are run.
R4=$STUDY/twoway/archive/round4
D=$STUDY/twoway/archive/cf
B=/tmp/cs/round4
[ -x $B/sim ] || bash $R4/runs/build.sh > /dev/null 2>&1
FM="matrix=uniform k=4 ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 r1clip=1 later_pool=1"
HSYM="honest=1 est=1 est_m=128 est_margin=1.15 abort_ratio=5.5 sw_dscale=1.1"
HASY="honest=1 est=1 est_m=128 est_margin=1.025 abort_ratio=4.5 sw_dscale=1.1"
SYMPT="bt_warm=0 float_prior=0.5 ratio=6.125 sw_alpha2=1.0"
MIXPT="kdist=4:0.5,5:0.5 bt_warm=1 ratio=4.5 sw_alpha2=0.8"
for g in "500 1500" "100 1900"; do set -- $g
  for pt in sym mix; do
    if [ $pt = sym ]; then X="$FM $SYMPT $HSYM"; else X="$FM max_rounds=40 $MIXPT $HASY"; fi
    for s in 7011 7012; do
      r=$($B/sim threads=3 n=100000 dA=$1 dB=$2 $X seed=$s trials=8 2>/dev/null | tail -1); [ -z "$r" ] && r='{"error":1}'
      echo "{\"tag\":\"old_${pt}_$1_$2\",\"seed\":$s,\"res\":$r}" >> $D/runs/old.jsonl
      echo "old_${pt}_$1_$2 seed $s done"
    done
  done
done
