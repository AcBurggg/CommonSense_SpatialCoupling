# Baselines from this binary (defaults = bidir_sim behaviour), symmetric case, 8 trials, seed=1
cd "$(dirname "$0")"
bash build.sh || exit 1
Q="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 matrix=uniform"
/tmp/cs/backtrack/sim $Q ratio=8.5 decoder=mp | tee -a results.jsonl | python3 ../summ.py "BASE mp"
/tmp/cs/backtrack/sim $Q ratio=7.0 decoder=bp | tee -a results.jsonl | python3 ../summ.py "BASE bp"
/tmp/cs/backtrack/sim $Q ratio=6.0 decoder=bp | tee -a results.jsonl | python3 ../summ.py "BASE bp"
