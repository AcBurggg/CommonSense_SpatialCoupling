#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Final runs for one seed: usage final.sh <seed>. trials=8, threads=3. Appends to results.jsonl.
D=$STUDY/twoway/archive/combined
bash $D/runs/build.sh parents >/dev/null
export OUT=$D/runs/results.jsonl
seed=$1
S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 seed=$seed"
A="n=100000 dA=200 dB=2000 k=5 trials=8 threads=3 seed=$seed"
CL="decoder=bp fp=end ctx=1 first=sw sethash=1 commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.01 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10"
BASE="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa decoder=jd commit_llr=1"
SWB="sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
SWR="sw_alpha=1.12 sw_alpha2=1.8 sw_inc=0.03"
r() { bash $D/runs/run.sh "$@" > /dev/null; }
# symmetric
r sym_baseline_bp     combined  $S matrix=uniform ratio=7.0 decoder=bp
r sym_costlayer_best  costlayer $S matrix=uniform ratio=7.5 $CL trace=1
r sym_jointdec_best   jointdec  $S ratio=7.0 decoder=jd smf=0 verify=2 commit_first=0.5
r sym_comb_v0         combined  $S matrix=uniform ratio=7.5 ${CL/fp=end/fp=sa} trace=1
r sym_comb_bytes      combined  $S matrix=uniform ratio=7.5 $BASE $SWB trace=1
r sym_comb_rounds     combined  $S matrix=uniform ratio=7.5 $BASE $SWR commit_first=0.5 trace=1
# asymmetric
r asym_baseline_bp    combined  $A matrix=uniform ratio=5.0 decoder=bp max_rounds=40
r asym_costlayer_best costlayer $A matrix=uniform ratio=5.0 $CL max_rounds=40 trace=1
r asym_jointdec_best  jointdec  $A ratio=5.0 decoder=jd smf=0 verify=2 commit_first=0.5
r asym_comb_v0        combined  $A matrix=uniform ratio=5.0 ${CL/fp=end/fp=sa} max_rounds=40 trace=1
r asym_comb_bytes     combined  $A matrix=uniform ratio=5.0 $BASE $SWB max_rounds=40 trace=1
r asym_comb_rounds    combined  $A matrix=uniform ratio=5.0 $BASE $SWR commit_first=0.5 max_rounds=40 trace=1
echo "seed $seed done"
