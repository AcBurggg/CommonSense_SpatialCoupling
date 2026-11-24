#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# more runs at the paper's large one-way points (|A| = 1,000,000): eight per point on fresh seeds, at the
# ratio of the report's table (1.02), with the method as the report describes it (one=1). The points with
# 1,500,000 differences and more are decoded for the common elements (ones = |A|). Output: paper_more.jsonl
# Two chains side by side, four threads each (a run at |B| = 3,500,000 needs about 1.4 GB).
D=$STUDY/oneway/irr
O=paper_more.jsonl
(
  THREADS=4 bash $D/runs/tq.sh $O 1100000  100000 8 301 "1.02" interp one=1
  THREADS=4 bash $D/runs/tq.sh $O 1200000  200000 8 302 "1.02" interp one=1
  THREADS=4 bash $D/runs/tq.sh $O 1500000  500000 8 303 "1.02" interp one=1
) &
(
  THREADS=4 bash $D/runs/tq.sh $O 2500000 1000000 8 305 "1.02" interp one=1
  THREADS=4 bash $D/runs/tq.sh $O 3000000 1000000 8 306 "1.02" interp one=1
  THREADS=4 bash $D/runs/tq.sh $O 3500000 1000000 8 307 "1.02" interp one=1
) &
wait
echo MORE1_DONE
