#!/bin/bash
# From H32 after hat35run.sh, with writable scratch space and active assertions.
set -euo pipefail
S=$(mktemp -d "${TMPDIR:?}"/signed.XXXXXXXX)
echo "job files in $S"
gccopts=(-std=c++17 -Wall -Wextra -ffp-contract=off -fno-fast-math -O3 -march=native)
python3 -B mark35tables.py
python3 -B mark35tri.py
python3 -B mark35guards.py
for n in mark35go mark35prod mark35pair mark35freq
do
    g++ "${gccopts[@]}" -fopenmp "$n.cpp" -o "$S/$n"
done
"$S/mark35freq" > "$S/freq.log"
g++ "${gccopts[@]}" ../H5/exportdual.cpp -o "$S/exportdual"
"$S/exportdual" "$S/dual.bin"
"$S/mark35go" 0 296 "$S"
"$S/mark35prod" 0 192 "$S"
"$S/mark35pair" "$S" "$S/dual.bin"
python3 -B mark35err.py "$S" "$S/freq.log"
rm -f "$S"/p{0..295}.{bnd,bin} "$S"/mn{0..191}.bin "$S"/dual.bin
echo "signed guards passed"
