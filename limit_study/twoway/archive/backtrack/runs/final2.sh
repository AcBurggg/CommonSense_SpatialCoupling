# New: BT decoder + diff blocking + per-element avoidance, symmetric case, 8 trials, seed=1
cd "$(dirname "$0")"
[ -x /tmp/cs/backtrack/sim ] || bash build.sh
Q="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 matrix=uniform decoder=bt bt_mode=2 fp=diff bp_float=1 resolving_round=-1 avoid_rounds=2"
for r in $@; do
/tmp/cs/backtrack/sim $Q ratio=$r | tee -a results.jsonl | python3 ../summ.py "NEW bt"
done
