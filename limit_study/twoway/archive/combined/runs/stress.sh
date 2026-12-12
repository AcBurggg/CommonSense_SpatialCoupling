#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Issue 1 stress test: is any hallucination pair ever missed by Bob's mod-q S_A rule?
# small scale n=20000, dA=dB=200, 64 trials per row. missed_total = true pairs Bob's rule did not
# flag (must be 0); missed_naive_total = pairs a naive "S_A == 0 mod q means empty" rule would miss;
# pairs_left_total = true pairs left at the end; ovf_rows_total = rows with S_A >= q reported by Alice.
D=$STUDY/twoway/archive/combined
bash $D/runs/build.sh parents >/dev/null
export OUT=$D/runs/stress.jsonl
SW="ctx=1 first=sw sethash=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1"
f() { bash $D/runs/run.sh "$@" | grep -o '"tag":"[^"]*\|"seed":[^,]*\|"ratio":[^,]*\|"modq":[^,]*\|"success":[^,]*\|"silent_errors":[^,]*\|"hash_detected":[^,]*\|"avg_rounds":[^,]*\|"avg_total_best_KB":[^,]*\|"pairs_left_total":[^,]*\|"missed_total":[^,]*\|"missed_naive_total":[^,]*\|"ovf_rows_total":[^,]*\|"max_SA":[^,]*\|"sa_mismatch":[^,]*\|"avg_pairs_found":[^,]*\|"avg_suspects":[^,]*' | tr '\n' ' '; echo; }
for seed in 5 6; do
  S="n=20000 dA=200 dB=200 k=5 trials=64 threads=6 matrix=uniform seed=$seed max_rounds=30"
  f stress_sw_ovf1 combined $S ratio=7.5 decoder=bp fp=sa commit_llr=1 $SW sa_ovf=1
  f stress_sw_ovf1_jd combined $S ratio=7.5 decoder=jd fp=sa commit_llr=1 commit_first=0.5 $SW sa_ovf=1
  f stress_sw_ovf0 combined $S ratio=7.5 decoder=bp fp=sa commit_llr=1 $SW sa_ovf=0
done
# exercise the overflow path: protocol mod q = 4 / 3 (first=cs cost model, cyclic BP), where S_A >= q
# is common; ratio 9, commit_llr=1, sethash on
for q in 4 3; do
  S="n=20000 dA=200 dB=200 k=5 trials=64 threads=6 matrix=uniform seed=5 max_rounds=30"
  f stress_q${q}_ovf1 combined $S ratio=9.0 decoder=bp fp=sa commit_llr=1 ctx=1 sethash=1 modq=$q sa_ovf=1
  f stress_q${q}_ovf0 combined $S ratio=9.0 decoder=bp fp=sa commit_llr=1 ctx=1 sethash=1 modq=$q sa_ovf=0
done
