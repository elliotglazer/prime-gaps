#!/bin/bash
set -euo pipefail
sha256sum -c hat35.sha256
python3 -B hat35tables.py
python3 -B hat35bounds.py
for name in hat35diag hat35base
do
    g++ -std=c++17 -Wall -Wextra -ffp-contract=off -fno-fast-math -O3 -march=native "${name}.cpp" -o "${name}"
    "./${name}"
done
