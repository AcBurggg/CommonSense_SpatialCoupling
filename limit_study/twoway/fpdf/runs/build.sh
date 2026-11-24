#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/fpdf
mkdir -p /tmp/cs/fpdf
if [ ! -x /tmp/cs/fpdf/fpdf ] || [ $D/fpdf.cpp -nt /tmp/cs/fpdf/fpdf ]; then
  g++ -O3 -march=native -ffast-math -std=c++17 -Wall -fopenmp -o /tmp/cs/fpdf/fpdf.new $D/fpdf.cpp -lpthread && mv -f /tmp/cs/fpdf/fpdf.new /tmp/cs/fpdf/fpdf || { echo BUILD_FAIL; exit 1; }
fi
