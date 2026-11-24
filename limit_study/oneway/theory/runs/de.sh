#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# usage: bash de.sh key=value ...   (rebuilds /tmp/cs/theory/de if missing or older than de.cpp;
# atomic rename so running jobs are not disturbed)
D=$STUDY/oneway/theory
mkdir -p /tmp/cs/theory
if [ ! -x /tmp/cs/theory/de ] || [ $D/de.cpp -nt /tmp/cs/theory/de ]; then
  T=/tmp/cs/theory/de.$$
  g++ -O3 -march=native -std=c++17 -o $T $D/de.cpp && mv -f $T /tmp/cs/theory/de || { echo BUILD_FAIL; exit 1; }
fi
exec /tmp/cs/theory/de "$@"
