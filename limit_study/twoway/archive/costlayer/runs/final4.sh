#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Final asymmetric runs: |A \ B| = 200, |B \ A| = 2000 (same grid as results/bidir_asym*.jsonl)
R=$STUDY/twoway/archive/costlayer/runs
export OUT=$R/results.jsonl   # (was final.jsonl in the first copy of the folder)
S="n=100000 dA=200 dB=2000 k=5 trials=8 threads=3 matrix=uniform trace=1"
NEW="decoder=bp fp=end ctx=1 first=sw sethash=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.01 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 max_rounds=40"
bash $R/run.sh asym_base_mp $S decoder=mp ratio=8.0
bash $R/run.sh asym_base_bp $S decoder=bp ratio=5.0 max_rounds=40
bash $R/run.sh asym_abl_end_ctx_bp $S decoder=bp ratio=5.0 max_rounds=40 fp=end ctx=1
# ratio 4.0 ran (0/8, BP threshold region); stopped during 4.5 (expected failure region, very slow
# at max_rounds=40). 5.0 / 5.5 are in final5.sh.
for r in 4.0; do bash $R/run.sh asym_new $S $NEW ratio=$r commit_llr=1; done
