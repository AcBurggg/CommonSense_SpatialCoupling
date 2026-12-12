#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Final asymmetric runs, part 2: new stack with the count-based noise rate (the moment fit on
# mod-8 residues is biased when y is skewed: |B \ A| = 10 |A \ B| puts mass on y >= 5 = -3 mod 8)
R=$STUDY/twoway/archive/costlayer/runs
export OUT=$R/results.jsonl   # (was final.jsonl in the first copy of the folder)
S="n=100000 dA=200 dB=2000 k=5 trials=8 threads=3 matrix=uniform trace=1"
NEW="decoder=bp fp=end ctx=1 first=sw sethash=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.01 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 max_rounds=40"
for r in 5.0 5.5; do bash $R/run.sh asym_new $S $NEW ratio=$r commit_llr=1; done
for r in 5.0 5.5; do bash $R/run.sh asym_new_cnt $S $NEW ratio=$r commit_llr=1 noise=count; done
