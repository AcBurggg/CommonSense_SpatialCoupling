#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
bash $STUDY/twoway/archive/combined/runs/build.sh parents >/dev/null
SW="decoder=bp fp=end ctx=1 first=sw sethash=1 commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.01 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10"
S="n=20000 dA=200 dB=200 k=5 trials=6 threads=6 seed=7 matrix=uniform ratio=7.5"
a=$(/tmp/cs/costlayer/sim $S $SW | sed 's/,"avg_secs":[0-9.]*//; s/,"variant".*//; s/}$//')
b=$(/tmp/cs/combined/sim $S $SW | sed 's/,"avg_secs":[0-9.]*//; s/,"variant".*//; s/}$//')
if [ "$a" == "$b" ]; then echo "COSTLAYER-IDENTICAL"; else echo "COSTLAYER-DIFF"; echo "$a"; echo "$b"; fi
exit 0
/tmp/cs/combined/sim $S ${SW/fp=end/fp=sa} trace=1
echo "--- jointdec parent vs combined exact-count mode"
/tmp/cs/jointdec/sim n=20000 dA=200 dB=200 k=5 trials=6 threads=6 seed=7 ratio=7.0 decoder=jd smf=0 verify=2 commit_first=0.5
/tmp/cs/combined/sim n=20000 dA=200 dB=200 k=5 trials=6 threads=6 seed=7 ratio=7.0 decoder=jd fp=sa commit_first=0.5 sa_strict=0 final_msg=0
