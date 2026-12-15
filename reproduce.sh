#!/usr/bin/env bash
# Runs every script of the paper and writes the output to out/.  Total time ~30 min on a laptop (beyond.py ~10 min,
# exact.py 3 several minutes).
set -e
cd "$(dirname "$0")"
mkdir -p out
for s in run2 run3c scale run3d run3e odd fullcheck spin2 stab1 gam nf1 crit3 beyond; do
  echo "== $s.py"; python3 -W ignore "$s.py" | tee "out/$s.txt"
done
python3 fig_broken.py out/fig_broken.pdf
for n in 2 3; do
  echo "== exact.py $n"; python3 exact.py "$n" | tee "out/exact$n.txt"
done
