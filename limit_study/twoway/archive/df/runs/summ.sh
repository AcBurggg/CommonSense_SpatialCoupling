#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
cd $STUDY/twoway/archive/df/runs && python3 ../summ.py "$@"
