#!/bin/bash
set -euo pipefail
# From team/H32 or its frozen replica.
base=$(realpath ../..)
s=$(mktemp -d "${TMPDIR:?}/lean.XXXXXXXX")
mkdir -p "$s/team/J3/lower/lean"
ln -s "$base"/gap162 "$s/"
for k in H14 H17 H20 H31 H32; do ln -s "$base/team/$k" "$s/team/"; done
cp ../J3/lower/{bare35.py,bare35seed.json} "$s/team/J3/lower/"
cp ../J3/lower/lean/{run.sh,formula.py,prep.py,total.py} "$s/team/J3/lower/lean/"
cd "$s/team/J3/lower/lean"
echo "$s"
for n in prep base mass virt; do bash run.sh "$n"; done
python3 -B total.py >total.log
cat prep.log base.log mass.log virt.log bounds.log total.log
cmp "$base/team/J3/lower/lean/hat35prices.dat" hat35prices.dat
