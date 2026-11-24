#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# fine-stage overhead scan (tuning seed 301); OV = list of ovh values
D=$STUDY/twoway/archive/cf
bash $D/runs/b2.sh >/dev/null 2>&1 || exit 1
for o in ${OV:-1.45 1.4}; do
  echo "== ovh=$o $@"
  bash $D/runs/r3.sh cov0=1.13 cov1=1.15 cov2=1.6 cadd2=8 cadd0=16 est_m=0.1 x_extra=0.2 ovh_last=2.0 c_dense=64 ovh=$o "$@" 2>&1 | grep -E "^  ok|^   L0" | grep -oE "ok [0-9]+/[0-9]+ det [0-9]+|[0-9.]+ KB = [0-9.]+x|fS [0-9.]+ fR [0-9.]+|\(info [0-9.]+\)|flagged [0-9.]+ bad [0-9.]+ WU [0-9.]+" | tr "\n" " "; echo
done
