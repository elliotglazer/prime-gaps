#!/bin/bash
# Invoke from the release replay script in a disposable directory.
set -euo pipefail
sha256sum -c --quiet manifest.sha256
s=$(mktemp -d "${TMPDIR:?}/gap158.XXXXXXXX")
cp -r sources/. "$s/"
cp checklean.sh leaves.py "$s/team/H32/"
cd "$s/team"
python3 -B H31/gapgatecert31.py | cmp - H31/gapgatecert31.inc
python3 -B H14/gap-vnodes.py | cmp - H14/gap-vnodes.inc
(cd H31; python3 -B gapgatetiny31.py)
(cd H14; python3 -B gap-vtiny.py)
cd H32
sha256sum -c --quiet mark35proof.sha256
bash checklean.sh | tee lean.new
bash hat35run.sh >hat.new
bash mark35run.sh |tee mark.new
python3 -B leaves.py lean.new mark.new
