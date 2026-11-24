#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Default flags must reproduce bidir_sim.cpp: compare every field up to avg_bp_iters (avg_secs is timing)
bash $STUDY/twoway/archive/combined/runs/build.sh parents
for args in "n=20000 dA=200 dB=200 k=5 ratio=7.0 decoder=bp trials=6 threads=3 seed=7" \
            "n=20000 dA=200 dB=200 k=5 ratio=8.5 decoder=mp trials=6 threads=3 seed=13" \
            "n=20000 dA=40 dB=400 k=5 ratio=5.0 decoder=bp trials=6 threads=3 seed=424242 max_rounds=40" \
            "n=100000 dA=1000 dB=1000 k=5 ratio=7.0 decoder=bp trials=3 threads=3 seed=424242"; do
  a=$(/tmp/cs/bidir/sim $args | sed 's/,"avg_secs".*//')
  b=$(/tmp/cs/combined/sim $args | sed 's/,"avg_secs".*//')
  if [ "$a" == "$b" ]; then echo "IDENTICAL: $args"; else echo "DIFF: $args"; echo "$a"; echo "$b"; fi
  echo "$b"
done
