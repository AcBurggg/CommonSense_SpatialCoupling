#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# coarse-only (level-1 coarse message incl. NACK/top-up rounds) with the frozen config, fresh seed 8010, 200 trials
D=$STUDY/twoway/archive/cf
for sd in 0 0.1; do
  bash $D/runs/hl.sh coarse.jsonl conly_sd$sd n=100000 a=1000 b=1000 trials=200 seed=8010 conly=1 est_sd=$sd > /dev/null
  tail -1 $D/runs/coarse.jsonl | python3 -c "
import json,sys
d=json.loads(sys.stdin.read()); L=d['levels'][0]
print('est_sd=$sd ok %d/%d avgKB %.4f coarse/Hemp %.4f /Hm %.4f  p %.0f/%.0f/%.0f Hm %.0f/%.0f/%.0f  bpfail %s osd %.2f nacks %.2f msgs %.3f' % (d['ok'], d['trials'], d['avg_KB'], L['coarse_over_Hemp'], L['coarse_over_Hmodel'], L['p0_bits'], L['p1_bits'], L['p2_bits'], L['p0_Hm'], L['p1_Hm'], L['p2_Hm'], L['bpfail'], L['osd'], L['nacks'], d['avg_msgs']))
"
done
