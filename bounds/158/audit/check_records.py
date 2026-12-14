"""Check the entire appendix record grammar and positivity requirements."""
from pathlib import Path
import json
import re
import string

import pymupdf
from check_encoding import signed, blocks, profiles

assert __debug__
root = Path(__file__).resolve().parents[1]
team = root / "computations/team/H32/gap158-v1/sources/team"
alphabet = string.digits + string.ascii_uppercase + string.ascii_lowercase


def expected(label, stream):
    rows = []
    for start in range(0, len(stream), 104):
        word = stream[start:start + 104]
        remainder = 0
        for ch in word:
            remainder = (62 * remainder + alphabet.index(ch)) % 65521
        rows.append(f"{label}{1+start//104:03} {word} {remainder:05}")
    return rows


def check_lines(source, records):
    groups = re.findall(r"\\begin\{verbatim\}(.*?)\\end\{verbatim\}", source, re.S)
    assert len(groups) == 21 == source.count(r"\begin{verbatim}") == source.count(r"\end{verbatim}")
    observed = []
    for i, group in enumerate(groups):
        lines = [" ".join(r.split()) for r in group.splitlines() if r.strip()]
        assert lines
        if 2 <= i < 8:
            letter = "F" if i < 5 else "U"
            assert lines.pop(0) == "No. s " + " ".join(letter + str(j) for j in range(4))
        observed.extend(lines)
    assert observed == records, "unmatched record, reordered row or altered field"


def check_seed(data):
    assert len(data) == 282
    prev_end, prev_q = 3190, 0
    for end, q, weights in data:
        assert type(end) is int and type(q) is int and end > prev_end and q > prev_q
        assert len(weights) == 82 and all(type(v) is int and v >= 0 for v in weights)
        assert weights[80] > 0 and weights[81] > 0
        prev_end, prev_q = end, q
    assert prev_end == 3477


def reject(fn, *args):
    try:
        fn(*args)
    except AssertionError:
        return
    raise AssertionError("Defective input accepted")


if __name__ == "__main__":
    tex = (root / "manuscript/chapters/data.tex").read_text(encoding="utf8")
    with pymupdf.open(root / "manuscript/prime-gaps.pdf") as doc:
        pdf = "\n".join(p.get_text() for p in doc)
    profiles(tex, pdf)
    raw = iter((team / "H32/hat35.dat").read_text().splitlines())
    next(raw)
    table = []
    for letter, count in (("F", 202), ("U", 180)):
        assert int(next(raw)) == count
        table.extend([f"{letter}{j:03} " + " ".join(next(raw).split()) for j in range(1, count+1)])
    assert next(raw, None) is None
    z, w = expected("Z", signed()), expected("W", blocks())
    rows = z + table + w
    check_lines(tex, rows)
    printed = [" ".join(l.split()) for l in pdf.splitlines() if re.match(r"^[ZW]\d{3}\s", l)]
    assert printed == z + w
    # Extractors may split profile columns into separate text lines.
    labels = re.findall(r"^[FU]\d{3}(?=\s)", pdf, re.M)
    assert labels == [row.split()[0] for row in table]
    for row in (z[0], w[0]):
        assert tex.count(row) == 1
        flip = "1" if row[5] == "0" else "0"
        for change in (row[:5] + flip + row[6:], row + " 1", row + "\nunknown", ""):
            reject(check_lines, tex.replace(row, change), rows)
    seed = json.loads((team / "J3/lower/bare35seed.json").read_bytes())
    check_seed(seed)
    for idx in [0, 1]:
        item = seed[1].copy()
        item[idx] = seed[0][idx]
        reject(check_seed, [seed[0], item] + seed[2:])
    for idx, value in [(0, -1), (80, 0), (81, 0)]:
        item = [*seed[0][:2], seed[0][2].copy()]
        item[2][idx] = value
        reject(check_seed, [item] + seed[1:])
    print("All 21 TeX blocks and", len(rows), "printed rows match the canonical records")
    print("282 increasing end/Q pairs, 23124 shares, positive final two weights per record")
    print("Rejected 8 malformed stream edits and 5 invalid schedule changes")
