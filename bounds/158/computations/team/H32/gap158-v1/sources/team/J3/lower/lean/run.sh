#!/bin/bash
set -eu
f=(-O3 -std=c++17 -Wall -Wextra -ffp-contract=off -fno-fast-math)
case "$1" in
prep)
  if ! test -e hat35.dat; then ln -s ../../../H32/hat35.dat .; fi
  python3 -B formula.py
  python3 -B prep.py >prep.log
  python3 -B ../../../H32/hat35bounds.py >bounds.log
  ;;
mass)
  g++ "${f[@]}" -I../../../H31 -DNODE=500 gapgatecert31.cpp -o "$TMPDIR/mass"
  "$TMPDIR/mass" 1500 >mass.log
  ;;
virt)
  g++ "${f[@]}" -I../../../H14 gap-vcert.cpp -o "$TMPDIR/virt"
  "$TMPDIR/virt" >virt.log
  ;;
base)
  g++ "${f[@]}" -march=native -I../../../H32 ../../../H32/hat35diag.cpp -o "$TMPDIR/diag"
  "$TMPDIR/diag" >diag.log
  g++ "${f[@]}" -march=native -I../../../H32 hat35base.cpp -o "$TMPDIR/base"
  "$TMPDIR/base" >base.log
  ;;
esac
