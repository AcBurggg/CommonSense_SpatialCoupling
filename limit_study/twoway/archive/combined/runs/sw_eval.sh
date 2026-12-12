#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# SW trade-off on the EVALUATION instances (seeds 7, 13, 424242, trials=8: the very instances of
# the final runs). The SW stage only changes first-message bits and adds 2 messages per NACK; the
# rest of the protocol is unaffected, so these rows combine additively with the full runs.
D=$STUDY/twoway/archive/combined
bash $D/runs/build.sh parents >/dev/null
export OUT=$D/runs/sw_eval.jsonl
SWP="decoder=bp first=sw sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_only=1 trials=8 threads=3"
for case in "n=100000 dA=1000 dB=1000 k=5 ratio=7.5" "n=100000 dA=200 dB=2000 k=5 ratio=5.0"; do
  for set in "sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.01" \
             "sw_alpha=1.16 sw_alpha2=1.8 sw_inc=0.01" \
             "sw_alpha=1.25 sw_alpha2=2.0 sw_inc=0.01" \
             "sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 sw_list=10 sw_nodup=1" \
             "sw_alpha=1.12 sw_alpha2=1.5 sw_inc=0.03 sw_list=10 sw_nodup=1" \
             "sw_alpha=1.12 sw_alpha2=1.8 sw_inc=0.03 sw_list=10 sw_nodup=1" \
             "sw_alpha=1.16 sw_alpha2=1.8 sw_inc=0.03 sw_list=10 sw_nodup=1" \
             "sw_alpha=1.25 sw_alpha2=2.0 sw_inc=0.03 sw_list=10 sw_nodup=1"; do
    for seed in 7 13 424242; do
      bash $D/runs/run.sh sweval combined $case $SWP seed=$seed $set > /dev/null
    done
  done
done
echo done
