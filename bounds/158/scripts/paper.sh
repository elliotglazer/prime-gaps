#!/usr/bin/env bash
set -euo pipefail
: "${TMPDIR:?Set TMPDIR to a writable scratch directory}"
cd "$(dirname "$0")/.."
export TMPDIR="$(mktemp -d "$(realpath "$TMPDIR")"/edition.XXXXXXXX)"
export PYTHONOPTIMIZE=0 PYTHONDONTWRITEBYTECODE=1
python3 -V
tectonic --version
python3 -B -c 'import numpy,scipy,pymupdf,sympy;print(numpy.__version__,scipy.__version__,pymupdf.VersionBind,sympy.__version__)'
mkdir -p "$TMPDIR/rebuild"
(cd manuscript && tectonic -C --untrusted --keep-logs --outdir "$TMPDIR/rebuild" main.tex)
python3 -B - "$TMPDIR/rebuild/main.pdf" <<'PY'
from pathlib import Path
import sys,hashlib,pymupdf
with pymupdf.open("manuscript/prime-gaps.pdf") as a,pymupdf.open(sys.argv[1]) as b:
    assert len(a)==len(b)>0
    for p,q in zip(a,b,strict=True):
        assert ''.join(p.get_text().split())==''.join(q.get_text().split()),p.number
    print("All pages match on extracting text",len(a))
PY
(cd computations/gap158/manuscript && python3 -B reprice.py ../../../manuscript/prime-gaps.pdf && python3 -B reprice.py "$TMPDIR/rebuild/main.pdf")
python3 -B audit/check_render.py "$TMPDIR/rebuild/main.pdf"
python3 -B audit/check_records.py
for check in check_math check_prices test_reprice; do python3 -B "audit/$check.py"; done
(cd computations/team/H42/review158v1 && python3 -B direct.py && python3 -B guards.py && python3 -B transform.py)
python3 -B audit/check_envelopes.py
python3 -B audit/check_trial.py
python3 -B audit/check_encoding.py
python3 -I -B audit/check_rational.py
python3 -I -B audit/localcheck.py
python3 -I -B audit/rows158.py
python3 -I -B audit/prices158.py manuscript/chapters/data.tex C1 C2 C3 C4 C5
