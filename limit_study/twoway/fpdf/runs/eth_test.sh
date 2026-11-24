#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# end-to-end test of the real-key pipeline on generated files:  eth_test.sh <dir with alice.txt bob.txt truth.txt>
# splits into 2 parts (each about the 1/1000 Ethereum shape), runs both, prints the totals.
D=$STUDY/twoway/fpdf
T=$1
mkdir -p /tmp/cs/fpdf /tmp/cs/ethtest/parts /tmp/cs/ethtest/out
rm -f /tmp/cs/ethtest/parts/* /tmp/cs/ethtest/out/*
g++ -O2 -std=c++17 -Wall -o /tmp/cs/fpdf/eth_split $D/eth_split.cpp || { echo BUILD_FAIL; exit 1; }
/tmp/cs/fpdf/eth_split $T/alice.txt $T/bob.txt /tmp/cs/ethtest/parts bits=1
echo "truth: $(cat $T/truth.txt)"
cat /tmp/cs/ethtest/parts/summary.txt
bash $D/runs/eth_real.sh /tmp/cs/ethtest/parts /tmp/cs/ethtest/out 1.30 2 3
tail -n 1 /tmp/cs/ethtest/out/*.err | cut -c1-220
echo ETH_TEST_DONE
