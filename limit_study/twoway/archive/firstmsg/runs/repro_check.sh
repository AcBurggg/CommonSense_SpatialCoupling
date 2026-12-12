#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# firstmsg with the new flags off vs combined_bt: every combined_bt JSON key except avg_secs must match.
D=$STUDY/twoway/archive/firstmsg
SC=$STUDY
mkdir -p /tmp/cs/repro_fm
g++ -O3 -march=native -std=c++17 -o /tmp/cs/repro_fm/cbt $SC/twoway/archive/combined_bt/sim.cpp -lpthread
g++ -O3 -march=native -std=c++17 -o /tmp/cs/repro_fm/fm $D/sim.cpp -lpthread
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
BT="decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
C1="n=20000 dA=200 dB=200 k=5 trials=12 threads=${RTH:-1} seed=3 matrix=uniform ratio=5.0 $STK $BT trace=1"
C2="n=100000 dA=1000 dB=1000 k=5 trials=3 threads=${RTH:-1} seed=7 matrix=uniform ratio=5.0 $STK $BT trace=1"
C3="n=100000 dA=200 dB=2000 k=5 trials=3 threads=${RTH:-1} seed=13 matrix=uniform ratio=4.5 max_rounds=40 $STK $BT trace=1"
C4="n=20000 dA=200 dB=200 k=4 trials=8 threads=${RTH:-1} seed=5 matrix=uniform ratio=6.0 $STK decoder=jd trace=1"
C5="n=20000 dA=200 dB=200 k=5 trials=8 threads=${RTH:-1} seed=5 matrix=uniform ratio=7.0 decoder=bp"
i=0
for C in "$C1" "$C2" "$C3" "$C4" "$C5"; do
  i=$((i+1))
  /tmp/cs/repro_fm/cbt $C > /tmp/cs/repro_fm/a$i.json
  /tmp/cs/repro_fm/fm $C > /tmp/cs/repro_fm/b$i.json
  python3 - /tmp/cs/repro_fm/a$i.json /tmp/cs/repro_fm/b$i.json "$i" <<'PY'
import json, sys
a = json.load(open(sys.argv[1])); b = json.load(open(sys.argv[2]))
diff = [k for k in a if k != 'avg_secs' and a[k] != b.get(k, '<missing>')]
print("config", sys.argv[3], "keys", len(a), "IDENTICAL" if not diff else "DIFF " + str(diff), "success", a['success'], "KB", a['avg_total_best_KB'])
PY
done
