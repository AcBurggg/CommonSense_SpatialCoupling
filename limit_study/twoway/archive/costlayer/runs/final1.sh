#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Final symmetric runs, part 1: baselines from this binary (defaults = bidir_sim.cpp) + ablations
R=$STUDY/twoway/archive/costlayer/runs
export OUT=$R/results.jsonl   # (was final.jsonl in the first copy of the folder)
S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 matrix=uniform trace=1"
bash $R/run.sh base_mp  $S decoder=mp ratio=8.5
bash $R/run.sh base_bp  $S decoder=bp ratio=7.0
bash $R/run.sh base_bp  $S decoder=bp ratio=7.5
bash $R/run.sh abl_end_mp      $S decoder=mp ratio=8.5 fp=end
bash $R/run.sh abl_end_ctx_mp  $S decoder=mp ratio=8.5 fp=end ctx=1
bash $R/run.sh abl_end_bp      $S decoder=bp ratio=7.0 fp=end
