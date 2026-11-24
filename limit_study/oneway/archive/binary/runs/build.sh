#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# build bsim (and the original probe for reproduction checks) into /tmp/cs/binary
D=$STUDY/oneway
mkdir -p /tmp/cs/binary
if [ ! -x /tmp/cs/binary/bsim ] || [ $D/archive/binary/bsim.cpp -nt /tmp/cs/binary/bsim ]; then
  g++ -O3 -march=native -std=c++17 -o /tmp/cs/binary/bsim $D/archive/binary/bsim.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
fi
if [ ! -x /tmp/cs/binary/probe ]; then
  g++ -O3 -march=native -std=c++17 -o /tmp/cs/binary/probe $D/theory/modq_probe.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
fi
