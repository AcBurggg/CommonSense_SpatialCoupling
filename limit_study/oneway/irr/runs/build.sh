#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# build osim into /tmp/cs/irr (rebuilds only when the source is newer)
D=$STUDY/oneway/irr
mkdir -p /tmp/cs/irr
if [ ! -x /tmp/cs/irr/osim ] || [ $D/osim.cpp -nt /tmp/cs/irr/osim ]; then
  g++ -O3 -march=native -ffast-math -std=c++17 -Wall -o /tmp/cs/irr/osim.new $D/osim.cpp -lpthread && mv -f /tmp/cs/irr/osim.new /tmp/cs/irr/osim || { echo BUILD_FAIL; exit 1; }
fi
