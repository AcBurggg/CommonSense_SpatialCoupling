STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
T=$STUDY/twoway/archive
H=$T/honest
B=/tmp/cs/honest/sim
R3=/tmp/cs/round3/sim
[ -x $B ] || bash $H/runs/build.sh
FM="matrix=uniform k=4 ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3"
SYM="n=100000 dA=1000 dB=1000 $FM ratio=6.0 sw_alpha2=1.0 r1clip=1 later_pool=1"
ASY="n=100000 dA=200 dB=2000 max_rounds=40 $FM ratio=5.5 sw_alpha2=0.8 r1clip=1 later_pool=1"
CBT="n=100000 dA=1000 dB=1000 k=5 matrix=uniform ratio=5.0 ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
# run TAG FILE BIN args... : appends {"tag","bin","args","res"} to FILE
run() { tag=$1; f=$2; bin=$3; shift 3; r=$($bin "$@" 2>/dev/null | tail -1); echo "{\"tag\":\"$tag\",\"bin\":\"$(basename $(dirname $bin))\",\"args\":\"$*\",\"res\":$r}" >> $f; echo "$tag done $(date +%T)"; }
# honest operating points (tuned on seed 1, see NOTES.md)
HSYM="est_m=128 est_margin=1.15 abort_ratio=5.5 sw_dscale=1.1"
HASY="est_m=128 est_margin=1.025 abort_ratio=4.5 sw_dscale=1.1"
# paper scale (chosen with model_paper.py from the n=100k curve; not tuned at paper scale)
PHSYM="est_m=512 est_margin=1.06 abort_ratio=5.5 sw_dscale=1.05"
PHASY="est_m=512 est_margin=1.0 abort_ratio=4.5 sw_dscale=1.05"
