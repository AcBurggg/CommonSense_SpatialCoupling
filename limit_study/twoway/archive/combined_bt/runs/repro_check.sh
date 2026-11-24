#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# bt off: combined_bt must reproduce combined/sim.cpp field for field (avg_secs excluded)
D=$STUDY/twoway/archive/combined_bt
bash $D/runs/build.sh check >/dev/null
rm -f $D/runs/repro_a.jsonl $D/runs/repro_b.jsonl
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa decoder=jd commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
C1="n=20000 dA=200 dB=200 k=5 trials=12 threads=6 seed=5 matrix=uniform ratio=7.5 $STK trace=1"
C2="n=100000 dA=1000 dB=1000 k=5 trials=3 threads=3 seed=7 matrix=uniform ratio=7.5 $STK trace=1"
C3="n=100000 dA=200 dB=2000 k=5 trials=3 threads=3 seed=13 matrix=uniform ratio=5.0 $STK max_rounds=40 trace=1"
C4="n=20000 dA=200 dB=200 k=5 trials=6 threads=6 seed=3 matrix=uniform ratio=7.0 decoder=bp"
C5="n=20000 dA=200 dB=200 k=5 trials=6 threads=6 seed=3 matrix=uniform ratio=7.5 ctx=1 first=sw sethash=1 fp=end decoder=bp commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.01 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10"
i=0
for C in "$C1" "$C2" "$C3" "$C4" "$C5"; do
  i=$((i+1))
  OUT=$D/runs/repro_a.jsonl bash $D/runs/run.sh c$i combined $C >/dev/null
  OUT=$D/runs/repro_b.jsonl bash $D/runs/run.sh c$i combined_bt $C >/dev/null
done
python3 -I $D/compare.py $D/runs/repro_a.jsonl $D/runs/repro_b.jsonl | tee $D/runs/repro_check.log
