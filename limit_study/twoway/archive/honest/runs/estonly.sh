#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
H=$STUDY/twoway/archive/honest
B=/tmp/cs/honest/sim_dev   # a build of ../sim.cpp made by hand at the time; no script builds it
F=$H/runs/estonly.jsonl
for m in 64 128 256 512 1024; do
 for c in "n=100000 dA=1000 dB=1000" "n=100000 dA=200 dB=2000" "n=1000000 dA=10000 dB=10000" "n=20000 dA=200 dB=200"; do
  r=$($B $c k=4 ratio=6 first=sw decoder=bt sethash=1 honest=1 est=1 est_only=1 est_m=$m trials=200 threads=1 seed=1 2>/dev/null | tail -1)
  echo "{\"tag\":\"estonly\",\"case\":\"$c\",\"m\":$m,\"res\":$r}" >> $F
  echo "$c m=$m $(echo $r | grep -o '"h_pre_KB":[0-9.]*\|"h_d1_rms":[0-9.]*\|"h_pse_levels":[0-9]*' | tr '\n' ' ')"
 done
done
