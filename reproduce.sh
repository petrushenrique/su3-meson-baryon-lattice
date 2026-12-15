#!/usr/bin/env bash
# Runs every script of the paper and writes the output to out/.  Total time ~1.7 h on a laptop (beyond_exotic.py ~20 min, frust_exact.py tens of min, beyond.py ~10 min,
# exact.py 3 several minutes).
set -e
cd "$(dirname "$0")"
mkdir -p out
for s in appB_check T_equals_C run2 run3c scale run3d run3e odd fullcheck spin2 spinW frust frust2 stab1 gam nf1 crit3 beyond beyond_exotic gscan frust_exact; do
  echo "== $s.py"; python3 -W ignore "$s.py" | tee "out/$s.txt"
done
python3 fig_sec3.py out
python3 fig_mech.py out/fig_mech.pdf
python3 fig_frust.py out/fig_frust.pdf
python3 fig_gscan.py out/fig_gscan.pdf
python3 fig_beyond.py out/fig_beyond.pdf
python3 fig_broken.py out/fig_broken.pdf
echo "== annspec_exact.py"; python3 annspec_exact.py 1 2 3 | tee out/annspec_exact.txt
for n in 2 3; do
  echo "== exact.py $n"; python3 exact.py "$n" | tee "out/exact$n.txt"
done
