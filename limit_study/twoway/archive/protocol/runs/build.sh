#!/usr/bin/env bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Build into /tmp/cs/protocol (WSL): bash build.sh
mkdir -p /tmp/cs/protocol
cd $STUDY && \
  g++ -O3 -march=native -std=c++17 -o /tmp/cs/protocol/sim twoway/archive/protocol/sim.cpp -lpthread && echo built
