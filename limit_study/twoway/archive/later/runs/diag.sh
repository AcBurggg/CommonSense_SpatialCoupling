#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive/later
bash $D/runs/build.sh ${BUILD:-check} >/dev/null
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
/tmp/cs/later/sim n=100000 dA=1000 dB=1000 k=5 trials=${T:-2} threads=2 seed=1 matrix=uniform ratio=5.0 $STK trace=1 verbose=${V:-4} "$@" 2>&1
