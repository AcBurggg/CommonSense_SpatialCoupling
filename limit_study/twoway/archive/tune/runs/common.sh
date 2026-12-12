STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# shared config strings (sourced)
T=$STUDY/twoway/archive/tune
R=$T/runs/run.sh
SYM="n=100000 dA=1000 dB=1000 trials=8"
ASY="n=100000 dA=200 dB=2000 trials=8 max_rounds=40"
SSYM="n=20000 dA=200 dB=200 trials=64"
SASY="n=20000 dA=40 dB=400 trials=64 max_rounds=40"
FM="matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 r1clip=1 later_pool=1"
R3S="k=4 ratio=6.0 sw_alpha2=1.0"
R3A="k=4 ratio=5.5 sw_alpha2=0.8"
