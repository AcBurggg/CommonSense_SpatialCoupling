#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# mix P1 (heavier rows, DE threshold 1.0194 at n/d = 101, opt_h120.log) at paper scale
D=$STUDY/oneway/irr
P1="2:0.2022,3:0.3463,6:0.1223,8:0.1765,16:0.0224,20:0.0634,30:0.0240,50:0.0224,100:0.0201,200:0.0003"
THREADS=4 bash $D/runs/q.sh h1p.jsonl "$P1" 1010000 10000 12 54 "8.55 8.45 8.40 8.35"
