# Ablations, symmetric case, 8 trials, seed=1. Usage: final3.sh TAG ratio... (TAG selects the variant)
cd "$(dirname "$0")"
[ -x /tmp/cs/backtrack/sim ] || bash build.sh
Q="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=3 matrix=uniform"
T=$1; shift
case $T in
  dec_only)   X="decoder=bt bt_mode=2 bp_float=1" ;;                                         # decoder change only, original SMF protocol
  dec_only_nf) X="decoder=bt bt_mode=2" ;;                                                   # LS decoder only (no floating), original protocol
  proto_bp)   X="decoder=bp fp=diff bp_float=1 resolving_round=-1 avoid_rounds=2" ;;         # protocol changes with the old BP
  diff_bp)    X="decoder=bp fp=diff" ;;                                                       # diff blocking alone
  diff_bp_fl) X="decoder=bp fp=diff bp_float=1" ;;                                            # + floating
esac
for r in $@; do
/tmp/cs/backtrack/sim $Q ratio=$r $X | tee -a results.jsonl | python3 ../summ.py "ABL $T"
done
