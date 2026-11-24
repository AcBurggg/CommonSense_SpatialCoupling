#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# later/sim with the new flags off must reproduce combined_bt/sim field for field
D=$STUDY/twoway/archive/later
bash $D/runs/build.sh check >/dev/null
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
BTW="decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
rm -f /tmp/cs/later/ra.jsonl /tmp/cs/later/rb.jsonl
while read -r tag args; do
  for b in combined_bt later; do
    out=$(/tmp/cs/$b/sim $args)
    echo "$out" | sed "s/^{/{\"tag\":\"$tag\",/" >> /tmp/cs/later/r_$b.jsonl
  done
done <<LIST
small_btw n=20000 dA=200 dB=200 k=5 trials=12 threads=4 seed=3 matrix=uniform ratio=5.0 $STK $BTW trace=1
small_jd n=20000 dA=200 dB=200 k=5 trials=12 threads=4 seed=4 matrix=uniform ratio=7.5 $STK decoder=jd trace=1
small_base n=20000 dA=200 dB=200 k=5 trials=8 threads=4 seed=5 ratio=7.0 decoder=bp
asym_btw n=100000 dA=200 dB=2000 k=5 trials=4 threads=4 seed=13 matrix=uniform ratio=4.5 max_rounds=40 $STK $BTW trace=1
LIST
cp /tmp/cs/later/r_combined_bt.jsonl $D/runs/repro_a.jsonl; cp /tmp/cs/later/r_later.jsonl $D/runs/repro_b.jsonl
rm -f /tmp/cs/later/r_*.jsonl
python3 $D/compare.py $D/runs/repro_a.jsonl $D/runs/repro_b.jsonl
