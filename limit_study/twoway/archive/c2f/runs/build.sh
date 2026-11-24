#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive/c2f
mkdir -p /tmp/cs/c2f
if [ ! -x /tmp/cs/c2f/c2f ] || [ $D/c2f.cpp -nt /tmp/cs/c2f/c2f ] || [ $D/core.h -nt /tmp/cs/c2f/c2f ]; then
  g++ -O3 -march=native -ffast-math -std=c++17 -Wall -fopenmp -o /tmp/cs/c2f/c2f.new $D/c2f.cpp -lpthread && mv -f /tmp/cs/c2f/c2f.new /tmp/cs/c2f/c2f || { echo BUILD_FAIL; exit 1; }
fi
