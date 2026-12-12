#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# first batch with groups (tuning seed 301)
D=$STUDY/twoway/archive/cf
bash $D/runs/b2.sh || exit 1
M0="2:0.3019,3:0.3677,4:0.1282,6:0.0052,8:0.1512,10:0.0150,12:0.0125,16:0.0094,20:0.0075,30:0.0015"
IRR="2:0.2092,3:0.2360,5:0.2755,6:0.0587,8:0.0426,12:0.0332,16:0.0180,20:0.0529,30:0.0664,50:0.0068,100:0.0008"
/tmp/cs/cf/cf2 n=100000 a=1000 b=1000 trials=48 threads=3 seed=301 cmix_d=$M0 cmix_m=$M0 cmix_s=$IRR cov0=1.2 dump=1 "$@" > /tmp/cs/cf/r3.json
python3 $D/s2.py /tmp/cs/cf/r3.json
