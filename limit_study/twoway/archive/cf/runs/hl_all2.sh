#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# final reported runs (frozen config: ovh_auto, ctop_max=5, geometric top-ups); fresh seeds 8001-8009
D=$STUDY/twoway/archive/cf
bash $D/runs/b2.sh >/dev/null 2>&1 || exit 1
H="bash $D/runs/hl.sh"
$H headline.jsonl sym1k          n=100000 a=1000 b=1000 trials=200 seed=8001
$H est.jsonl      est_sd0        n=100000 a=1000 b=1000 trials=48 seed=8002 est_sd=0
$H est.jsonl      est_sd0.1      n=100000 a=1000 b=1000 trials=48 seed=8002 est_sd=0.1
$H est.jsonl      bias+0.2       n=100000 a=1000 b=1000 trials=48 seed=8002 est_bias=0.2
$H est.jsonl      bias-0.2       n=100000 a=1000 b=1000 trials=48 seed=8002 est_bias=-0.2
$H est.jsonl      bias-0.1       n=100000 a=1000 b=1000 trials=48 seed=8002 est_bias=-0.1
$H asym.jsonl     a1000_b1000    n=100000 a=1000 b=1000 trials=48 seed=8008
$H scale.jsonl    n20k_200       n=20000 a=200 b=200 trials=200 seed=8003
$H scale.jsonl    nd20           n=40000 a=1000 b=1000 trials=48 seed=8005
$H scale.jsonl    nd1000         n=2000000 a=1000 b=1000 trials=48 seed=8006
$H asym.jsonl     a200_b2000     n=100000 a=200 b=2000 trials=48 seed=8007
$H asym.jsonl     a500_b1500     n=100000 a=500 b=1500 trials=48 seed=8008
$H asym.jsonl     a100_b1900     n=100000 a=100 b=1900 trials=48 seed=8009
$H scale.jsonl    n1M_10k        n=1000000 a=10000 b=10000 trials=6 seed=8004
