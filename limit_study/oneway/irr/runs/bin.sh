#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# bin.sh -- sourced by the runners: builds the one-way simulator when its source is newer and sets $OSIM.
# The binary lives in the Linux home directory (/tmp is wiped whenever WSL shuts down); the lock keeps two
# runners that start together from building at the same time.
D=$STUDY/oneway/irr
BIN=$HOME/cs_bin
mkdir -p $BIN
SRCNAME=${SRCNAME:-osim}   # another source file of the simulator can be chosen with SRCNAME=<name>
OSIM=$BIN/${SRCNAME}5
(
  flock 9
  if [ ! -x $OSIM ] || [ $D/$SRCNAME.cpp -nt $OSIM ]; then
    g++ -O3 -march=native -ffast-math -std=c++17 -Wall -o $OSIM.new $D/$SRCNAME.cpp -lpthread && mv -f $OSIM.new $OSIM || { echo BUILD_FAIL; exit 1; }
  fi
) 9> $BIN/build.lock || exit 1
