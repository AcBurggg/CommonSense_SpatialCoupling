#!/bin/bash
# Build the backtrack simulator into /tmp/cs/backtrack (WSL). Usage: bash build.sh
set -e
mkdir -p /tmp/cs/backtrack
cd "$(dirname "$0")"
g++ -O3 -march=native -std=c++17 -o /tmp/cs/backtrack/sim ../sim.cpp -lpthread
