#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# SW first-message rate sweep (sw_only=1: only the first message is simulated, same instances as
# full runs with the same seed/trial index). Tuning seed 1001 (48 instances), NOT an evaluation seed.
D=$STUDY/twoway/archive/combined
bash $D/runs/build.sh parents >/dev/null
export OUT=$D/runs/sw_sweep.jsonl
SWP="decoder=bp first=sw sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_only=1 trials=48 threads=6 seed=1001"
for case in "n=100000 dA=1000 dB=1000 k=5 ratio=7.5" "n=100000 dA=1000 dB=1000 k=5 ratio=7.0" "n=100000 dA=200 dB=2000 k=5 ratio=5.0"; do
  for a1 in 1.08 1.12 1.16 1.20 1.25; do
    for a2 in 1.5 2.0 2.5; do
      bash $D/runs/run.sh swgrid combined $case $SWP sw_alpha=$a1 sw_alpha2=$a2 sw_inc=0.01 | grep -o '"ratio":[^,]*\|"dA":[^,]*\|"avg_rounds[^,]*\|"avg_first_KB[^,]*\|"sw_inc_plane[^,]*\|"sw_fail[^,]*' | tr '\n' ' '; echo " a1=$a1 a2=$a2"
    done
  done
done
