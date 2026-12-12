#!/usr/bin/env bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Final numbers (seed=1, same seeds for every row). Appends to results.jsonl.
# Run from WSL after build.sh:  bash final.sh [sym|asym|neg|all]
D=$STUDY/twoway/archive/protocol
OUT=$D/runs/results.jsonl
R="bash $D/runs/run.sh $OUT"
# the new protocol ("fresh/fold" ping-pong with re-sized messages + 3-step hallucination check)
NEW="proto=fresh fp_mode=3 msg_type=fold fold_ratio=8 fold_ow_ratio=7 tau=1 rest_ratio=6.5"
what=${1:-all}

if [ "$what" = sym ] || [ "$what" = all ]; then
  C="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 seed=1 matrix=uniform"
  # baselines from this binary (unchanged CommonSense ping-pong + cost model)
  $R "$C" "ratio=8.5 decoder=mp" "ratio=7.0 decoder=bp" "ratio=8.0 decoder=bp" "ratio=9.0 decoder=bp"
  # new protocol
  $R "$C $NEW" "ratio=7.5" "ratio=8.0" "ratio=8.5"
  # variants: noisy steps as fresh (re-randomised, Slepian-Wolf coded) sketches; 2-message SMF check
  $R "$C $NEW" "ratio=8.0 msg_type=auto_fold" "ratio=8.0 fp_mode=1"
fi

if [ "$what" = asym ] || [ "$what" = all ]; then
  C="n=100000 dA=200 dB=2000 k=5 trials=8 threads=3 seed=1 matrix=uniform"
  $R "$C" "ratio=8.0 decoder=mp" "ratio=5.0 decoder=bp" "ratio=6.0 decoder=bp"
  $R "$C $NEW" "ratio=5.0" "ratio=5.5" "ratio=6.0" "ratio=6.0 msg_type=auto_fold"
fi

if [ "$what" = neg ] || [ "$what" = all ]; then
  # negative results (4 trials): coupled first message; coupled fresh one-way sketches; SMF
  # fingerprints with every sketch; first message below Bob's partial-decoding threshold
  C="n=100000 dA=1000 dB=1000 k=5 trials=4 threads=3 seed=1"
  $R "$C $NEW" "ratio=8.0 matrix=sc wfrac=0.1 offsets=tle bp_iters=2000" "ratio=8.0 matrix=uniform fp_mode=0" \
     "ratio=8.0 matrix=uniform msg_type=fold fold_ratio=6.5" "ratio=7.0 matrix=uniform"
  C="n=100000 dA=200 dB=2000 k=5 trials=4 threads=3 seed=1 matrix=uniform"
  $R "$C $NEW" "ratio=6.0 msg_type=auto ow_matrix=sc ow_k=8 ow_ratio=5" "ratio=4.5"
fi

if [ "$what" = hybrid ] || [ "$what" = all ]; then
  # final protocol: hybrid fold/fresh rule (heavy-noise or stalled steps get a fresh sketch)
  H="proto=fresh fp_mode=3 msg_type=hybrid fold_ratio=8 fold_ow_ratio=7 tau=1 rest_ratio=6.5"
  $R "n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 seed=1 matrix=uniform $H" "ratio=7.0" "ratio=7.5" "ratio=8.0" "ratio=8.5"
  $R "n=100000 dA=200 dB=2000 k=5 trials=8 threads=3 seed=1 matrix=uniform $H" "ratio=5.0" "ratio=6.0"
fi
