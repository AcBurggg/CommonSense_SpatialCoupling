# Asymmetric case |A\B|=200, |B\A|=2000, 8 trials, seed=1. Usage: final4.sh TAG ratio...
cd "$(dirname "$0")"
[ -x /tmp/cs/backtrack/sim ] || bash build.sh
Q="n=100000 dA=200 dB=2000 k=5 trials=8 threads=3 matrix=uniform"
T=$1; shift
case $T in
  base_mp) X="decoder=mp" ;;
  base_bp) X="decoder=bp max_rounds=40" ;;
  new)     X="decoder=bt bt_mode=2 fp=diff bp_float=1 resolving_round=-1 avoid_rounds=2 max_rounds=40" ;;
  dec_only) X="decoder=bt bt_mode=2 bp_float=1 max_rounds=40" ;;
esac
for r in $@; do
/tmp/cs/backtrack/sim $Q ratio=$r $X | tee -a results.jsonl | python3 ../summ.py "ASYM $T"
done
