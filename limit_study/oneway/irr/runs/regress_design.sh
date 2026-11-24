#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# regress_design.sh -- checks that an edit to the design tools (de_lp.py, de_mix.py) or to pick_mix.py
# did not change what they compute.
#
#   bash regress_design.sh          run the fixed set below and compare with regress_design_expected.txt
#   bash regress_design.sh record   write regress_design_expected.txt (only after a change meant to change results)
#
# Needs a python with numpy: PY=python3 bash regress_design.sh picks another one. A few minutes.
# The seconds each tool prints at the end of a line are left out of the comparison.
PY=${PY:-python}
$PY -c "import numpy" 2> /dev/null || { echo "REGRESS_SKIPPED: '$PY' is missing or has no numpy; choose another with PY=python3"; exit 1; }
D=$STUDY/oneway/irr
T=$STUDY/twoway/fpdf
M101="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
KS="2:0.1022,3:0.3345,5:0.2211,6:0.0878,8:0.0647,12:0.0470,16:0.0297,20:0.0550,30:0.0579"

NEW=$(mktemp)
{
  echo "# de_lp.py: design value of the table mix for n/d = 101"
  $PY $D/de_lp.py thr "$M101" nd=101
  echo "# de_lp.py: one step of the LP from that mix, at a given number of rows"
  $PY $D/de_lp.py opt "2,3,7,8,16,20,40,50,100,150" start="$M101" nd=101 r=8.25 iters=1
  echo "# de_mix.py: design value with two kinds of variables (prior classes)"
  $PY $T/de_mix.py thr "$KS" classes=96910:1000,1212000:1000
  echo "# pick_mix.py"
  for nd in "2000000 1000000" "1500000 500000" "1010000 10000" "3963000 10000" "3500000 2500000"; do
    echo "$nd: $($PY $D/pick_mix.py $nd interp)"
  done
} 2>&1 | tr -d '\r' | sed -E 's/ +[0-9]+s$//' > $NEW

if [ "$1" = "record" ]; then
  cp $NEW $D/runs/regress_design_expected.txt
  echo "REGRESS_RECORDED $(grep -c . $NEW) lines"
elif diff $D/runs/regress_design_expected.txt $NEW > /dev/null; then
  echo "REGRESS_OK $(grep -c . $NEW) lines identical"
else
  echo "REGRESS_DIFF"
  diff $D/runs/regress_design_expected.txt $NEW | cut -c1-300 | head -20
fi
rm -f $NEW
