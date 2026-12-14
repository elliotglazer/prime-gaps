#!/usr/bin/env bash
# Separate run of the frozen marked-cell generator with a check in every cell.
# Use only after the full replay has restored and verified its inputs.
set -euo pipefail
audit=$(cd "$(dirname "$0")" && pwd)
dir=$(mktemp -d "${TMPDIR:?}/marked-audit.XXXXXXXX")
echo "Checking regenerated marked tables in $dir"
flags=(-std=c++17 -O3 -ffp-contract=off -fno-fast-math)
g++ "${flags[@]}" "$audit/check_environment.cpp" -o "$dir/generic"
"$dir/generic"
flags+=(-march=native -fopenmp)
# Instrument a fresh copy only. Check inside the actual parallel cell loop.
python3 -B - "$dir/go.cpp" <<'PY'
from pathlib import Path
import sys
s=Path("mark35go.cpp").read_text()
marker="void cell(int n,string path){"
assert s.count(marker)==1
Path(sys.argv[1]).write_text('#include <cfenv>\n#include <limits>\n'+s.replace(marker,marker+"""
 for (int width : {53,64}) {
    assert(std::fegetround()==FE_TONEAREST);
    if(width==53){
       volatile double v=std::numeric_limits<double>::min(), h=v/2;
       assert(h>0 && 2*h==v);
    }else{
       volatile long double v=std::numeric_limits<long double>::min(), h=v/2;
       assert(h>0 && 2*h==v);
    }
 }
"""))
PY
g++ "${flags[@]}" -I. "$dir/go.cpp" -o "$dir/cells"
"$dir/cells" 0 296 "$dir" >"$dir/cells.log"
g++ "${flags[@]}" mark35freq.cpp -o "$dir/freq"
"$dir/freq" >"$dir/freq.log"
(cd "$dir" && sha256sum -c --quiet "$TMPDIR/cell.sha256")
echo "Matched 296 binary cell inputs, 296 bound records and the frequency log to the contraction run"
python3 -B mark35err.py "$dir" "$dir/freq.log"
python3 -B "$audit/check_marked.py" "$dir"
