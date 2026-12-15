#!/usr/bin/env bash
# Runs every script of the paper and writes the output to out/.  Total time ~15-25 min on a laptop
# (exact.py 3 alone takes several minutes).
set -e
cd "$(dirname "$0")"
mkdir -p out
for s in run2 run3c scale run3d run3e odd fullcheck spin2 crit3; do
  echo "== $s.py"; python3 -W ignore "$s.py" | tee "out/$s.txt"
done
for n in 2 3; do
  echo "== exact.py $n"; python3 exact.py "$n" | tee "out/exact$n.txt"
done
