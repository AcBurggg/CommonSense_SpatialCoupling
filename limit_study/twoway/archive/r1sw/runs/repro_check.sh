#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# r1sw flags off must reproduce combined_bt field for field (avg_secs excluded); small-scale configs
D=$STUDY/twoway/archive/r1sw
bash $D/runs/build.sh check >/dev/null || exit 1
rm -f $D/runs/repro_a.jsonl $D/runs/repro_b.jsonl
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
C1="n=20000 dA=200 dB=200 k=5 trials=12 threads=4 seed=5 matrix=uniform ratio=5.0 $STK decoder=bt bt_mode=2 sa_float=1 bt_warm=1 trace=1"
C2="n=20000 dA=200 dB=200 k=5 trials=8 threads=4 seed=5 matrix=uniform ratio=7.5 $STK decoder=jd trace=1"
C3="n=20000 dA=40 dB=400 k=5 trials=8 threads=4 seed=6 matrix=uniform ratio=4.5 $STK decoder=bt bt_mode=2 sa_float=1 bt_warm=1 max_rounds=40 trace=1"
C4="n=20000 dA=200 dB=200 k=5 trials=6 threads=4 seed=3 matrix=uniform ratio=7.0 decoder=bp"
i=0
for C in "$C1" "$C2" "$C3" "$C4"; do
  i=$((i+1))
  OUT=$D/runs/repro_a.jsonl bash $D/runs/run.sh c$i combined_bt $C >/dev/null
  OUT=$D/runs/repro_b.jsonl bash $D/runs/run.sh c$i r1sw $C >/dev/null
done
python3 -I $D/compare.py $D/runs/repro_a.jsonl $D/runs/repro_b.jsonl | tee $D/runs/repro_check.log
