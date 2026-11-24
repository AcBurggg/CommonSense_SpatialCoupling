#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# headline / stress / scale / asymmetry runs of cf2 with the frozen config. Fresh seeds 8001+, given by the caller (tuning used 301-403).
# usage: bash hl.sh OUT.jsonl TAG  key=value...   (appends one JSON line {"tag":TAG,...} to OUT)
D=$STUDY/twoway/archive/cf
[ -x /tmp/cs/cf/cf2 ] || bash $D/runs/b2.sh >/dev/null 2>&1 || exit 1
OUT=$1; TAG=$2; shift 2
M0="2:0.3019,3:0.3677,4:0.1282,6:0.0052,8:0.1512,10:0.0150,12:0.0125,16:0.0094,20:0.0075,30:0.0015"
IRR="2:0.2092,3:0.2360,5:0.2755,6:0.0587,8:0.0426,12:0.0332,16:0.0180,20:0.0529,30:0.0664,50:0.0068,100:0.0008"
CFG="threads=3 cmix_d=$M0 cmix_m=$M0 cmix_s=$IRR cov0=1.13 cov1=1.15 cov2=1.6 cadd2=8 cadd0=16 est_m=0.1 x_extra=0.2 ovh_last=2.0 c_dense=64"
/tmp/cs/cf/cf2 $CFG "$@" 2>/dev/null | grep '^{' | sed "s/^{/{\"tag\":\"$TAG\",/" >> $D/runs/$OUT
tail -1 $D/runs/$OUT | python3 $D/s2.py /dev/stdin | sed -n 2p | sed "s/^/$TAG /"
