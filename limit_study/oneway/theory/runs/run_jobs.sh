#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# usage: bash run_jobs.sh JOBFILE OUTFILE P   -- each line of JOBFILE = de.cpp arguments
cd $STUDY/oneway/theory/runs
bash de.sh mode=unit q=2 >/dev/null
grep -v '^#' $1 | grep . | xargs -P ${3:-1} -I{} bash -c 'S=$(date +%s); R=$(bash de.sh {}); echo "${R%\}},\"secs\":$(( $(date +%s)-S ))}"' >> $2
echo DONE
