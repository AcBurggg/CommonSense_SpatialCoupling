#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# exact/asymptotic bounds table (single thread, ~1 min)
cd $STUDY/oneway/theory/runs || exit 1
mkdir -p /tmp/cs/theory
g++ -O2 -std=c++17 -o /tmp/cs/theory/bounds ../bounds.cpp || { echo BUILD_FAIL; exit 1; }
time /tmp/cs/theory/bounds > ../raw/bounds.txt
cat ../raw/bounds.txt
