#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive/cf
mkdir -p /tmp/cs/cf
if [ ! -x /tmp/cs/cf/cf2 ] || [ $D/cf2.cpp -nt /tmp/cs/cf/cf2 ]; then
  g++ -O3 -march=native -std=c++17 -Wall -o /tmp/cs/cf/cf2.new $D/cf2.cpp -lpthread && mv -f /tmp/cs/cf/cf2.new /tmp/cs/cf/cf2 || { echo BUILD_FAIL; exit 1; }
fi
