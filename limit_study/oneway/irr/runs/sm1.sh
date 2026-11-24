#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# small sizes (NOTES_2026-11-23.md section 2): 300, 1,000 and 3,000 differences at n/d = 101.
#   1  1,000 differences, one message, no fallback: six mixes at 9.0 rows per difference (E, D, P2, R70,
#      R50, C; names as in INDEX.md), 192 runs each, seed 401
#   2  with the second attempt and the second message (retry=0.5 topup=0.02 topup_chk=0.02, up to 8
#      requests), seed 411: mix E at 1,000 differences (9.2, 9.0, 8.8, 8.6 rows) and at 300 (10.0, 9.6,
#      9.2, 8.8 rows), 192 runs a line; mixes E and P2 at 3,000 (8.8, 8.7, 8.6 rows), 48 runs a line
# In a line of part 2: ok = exact at the end, ok_one = exact with the first message alone, base_over_lb =
# cost of the first message, cost_over_lb = average cost with the second messages counted.
# Output: small.jsonl, in this order.
D=$STUDY/oneway/irr
E="2:0.2076,3:0.2746,5:0.2001,6:0.0787,8:0.0576,12:0.0431,16:0.0231,20:0.0518,30:0.0529,50:0.0092,100:0.0014"
DD="2:0.2092,3:0.2360,5:0.2755,6:0.0587,8:0.0426,12:0.0332,16:0.0180,20:0.0529,30:0.0664,50:0.0068,100:0.0008"
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
R70="2:0.1444,3:0.4419,7:0.0177,8:0.2525,20:0.0808,40:0.0268,50:0.0152,100:0.0114,150:0.0093"
R50="2:0.1039,3:0.4993,8:0.2102,12:0.0805,20:0.0067,30:0.0566,40:0.0158,50:0.0027,100:0.0181,150:0.0064"
C="2:0.2110,3:0.2024,4:0.0002,5:0.3522,6:0.0313,8:0.0296,12:0.0246,16:0.0056,20:0.0481,30:0.0951"
export THREADS=${THREADS:-12}
A="one=1 ef_cw=1 iters=1500 giveup=250"
for KD in $E $DD $P2 $R70 $R50 $C; do
  bash $D/runs/q.sh small.jsonl "$KD" 101000 1000 192 401 "9.0" $A
done
F="$A retry=0.5 topup=0.02 topup_chk=0.02 topup_max=8"
bash $D/runs/q.sh small.jsonl "$E" 101000 1000 192 411 "9.2 9.0 8.8 8.6" $F
bash $D/runs/q.sh small.jsonl "$E" 30300 300 192 411 "10.0 9.6 9.2 8.8" $F
bash $D/runs/q.sh small.jsonl "$E" 303000 3000 48 411 "8.8 8.7 8.6" $F
bash $D/runs/q.sh small.jsonl "$P2" 303000 3000 48 411 "8.8 8.7 8.6" $F
echo SM1_DONE
