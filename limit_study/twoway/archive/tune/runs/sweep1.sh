#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# seed-1 ratio sweep at round3 margins, k=4 (+ k=3, k=5 near their optima)
source $STUDY/twoway/archive/tune/runs/common.sh
K5="k=5 sw_f2=0.45 sw_fh=0.05 sw_dmax=20"
for r in 5.5 5.75 6.0 6.25; do bash $R s1_sym_k4_r$r 1 $SYM $FM k=4 ratio=$r sw_alpha2=1.0; done
for r in 4.5 4.75 5.0 5.25 5.5; do bash $R s1_asy_k4_r$r 1 $ASY $FM k=4 ratio=$r sw_alpha2=0.8; done
for r in 4.5 5.0 5.5; do bash $R s1_sym_k5_r$r 1 $SYM $FM $K5 ratio=$r sw_alpha2=1.2; done
for r in 4.0 4.5 5.0; do bash $R s1_asy_k5_r$r 1 $ASY $FM $K5 ratio=$r sw_alpha2=1.0; done
for r in 8.0 9.0; do bash $R s1_sym_k3_r$r 1 $SYM $FM k=3 ratio=$r sw_alpha2=1.0; done
for r in 6.0 7.0; do bash $R s1_asy_k3_r$r 1 $ASY $FM k=3 ratio=$r sw_alpha2=0.8; done
echo ALLDONE
