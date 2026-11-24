#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# heavier-row mixes P1 (thr 1.0194) and P2 (thr 1.0106), n/d = 101: more seeds at paper scale, then d = 100K
D=$STUDY/oneway/irr
P1="2:0.2022,3:0.3463,6:0.1223,8:0.1765,16:0.0224,20:0.0634,30:0.0240,50:0.0224,100:0.0201,200:0.0003"
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
THREADS=4 bash $D/runs/q.sh h2p.jsonl "$P1" 1010000 10000 12 55 "8.55 8.50"
THREADS=4 bash $D/runs/q.sh h2p.jsonl "$P2" 1010000 10000 12 54 "8.55 8.45 8.40"
THREADS=2 bash $D/runs/q.sh h2L.jsonl "$P1" 10100000 100000 4 56 "8.40 8.35 8.30" iters=1500 giveup=250
THREADS=2 bash $D/runs/q.sh h2L.jsonl "$P2" 10100000 100000 4 56 "8.35 8.30 8.25" iters=1500 giveup=250
