#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# chain comparison with the one-step chain: stops the runs of cm3.sh / cm4.sh, which were
# started before that chain existed, and runs the sparse rate, the paper-size jobs and the mid rates again
D=$STUDY/oneway/irr
# caution: the two kill lines below stop, by name, every running one-way simulator job of these sizes on the machine
for p in $(pgrep -f "cm3.sh|cm4.sh|xargs -P 4|tqc.sh|q.sh cmp_sparse"); do kill $p 2>/dev/null; done
sleep 1
for p in $(pgrep -f "osim5 n=1010000|osim5 n=1[125]00000|osim5 n=[23][05]00000"); do kill $p 2>/dev/null; done
# (main source osim.cpp)
source $D/runs/bin.sh
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
( THREADS=4 bash $D/runs/q.sh cmp_sparse_u.jsonl "$P2" 1010000 10000 24 77 "8.45 8.40" cmp=1 cyc=1 ef=1; echo SPARSE_DONE ) &
( cat $D/runs/cm4.jobs | xargs -P 4 -L 1 bash -c 'bash '$D'/runs/tqc.sh cmp_paper_u.jsonl $0 $1 $2 $3 $4 interp'; echo PAPER_DONE ) &
( until ! pgrep -f "cm2.sh" > /dev/null; do sleep 10; done
  export THREADS=4
  bash $D/runs/tq.sh cmp_mid_u.jsonl  50000 10000 16 98 "1.045 1.03" interp cmp=1 cyc=1 ef=1
  bash $D/runs/tq.sh cmp_mid_u.jsonl 124000 10000 16 91 "1.045 1.03" interp cmp=1 cyc=1 ef=1
  bash $D/runs/tq.sh cmp_mid_u.jsonl 309000 10000 16 92 "1.045 1.03" interp cmp=1 cyc=1 ef=1
  bash $D/runs/tq.sh cmp_mid_u.jsonl 640000 10000 16 93 "1.045 1.03" interp cmp=1 cyc=1 ef=1
  echo MID_DONE ) &
wait
echo CMU_DONE
