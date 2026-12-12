#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Final symmetric runs, part 2: ablations + the full new stack across ratios
R=$STUDY/twoway/archive/costlayer/runs
export OUT=$R/results.jsonl   # (was final.jsonl in the first copy of the folder)
S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 matrix=uniform trace=1"
NEW="decoder=bp fp=end ctx=1 first=sw sethash=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.01 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10"
bash $R/run.sh abl_end_ctx_bp  $S decoder=bp ratio=7.0 fp=end ctx=1
bash $R/run.sh abl_end_ctx_bp  $S decoder=bp ratio=7.5 fp=end ctx=1 commit_llr=1
for r in 7.0 7.5; do bash $R/run.sh new $S $NEW ratio=$r commit_llr=1; done
bash $R/run.sh base_bp $S decoder=bp ratio=8.0
