"""Re-encode every appendix field from the frozen inputs, without check.py.

The other direction (PDF to files, including powers, layout and offsets) is
checked by check.py. Only the forward direction is implemented here.
"""
from hashlib import sha256
from itertools import combinations_with_replacement, groupby
import json
from pathlib import Path
import re
import string

import pymupdf

assert __debug__
base = Path(__file__).resolve().parents[1] / "."
src = base / "computations/team/H32/gap158-v1/sources"
alphabet = string.digits + string.ascii_uppercase + string.ascii_lowercase


def digits(x, width=1):
    assert type(x) == int and x >= 0
    result = ""
    while x:
        x, a = divmod(x, 62)
        result = alphabet[a] + result
    return result.zfill(width)


def signed():
    rows = json.loads((base / "computations/gap162/source/v1/rows.json").read_text())
    assert len(rows) == 5
    z = ""
    for (a, stop, r, pairs), start in zip(rows, (1,686,1607,2464,4020), strict=True):
        assert len(z)+1 == start
        m = 200 - 2*a
        keys = [*range(1-r, 1-m), 0]
        for size in range(1, 5):
            for bins in combinations_with_replacement(range(m//4, (a-1)//4+1), size):
                lower = [max(m, i*4) for i in bins]
                if sum(lower)-max((t for t in lower if t < stop), default=0) < a:
                    key = 0
                    for i in bins:
                        key = 128*key + i
                    keys.append((size << 52) + key)
        keys.extend(i << 52 for i in range(5, (a-1)//m+2))
        values = dict(pairs)
        assert len(values) == len(pairs) and len(keys) == len(set(keys))
        for key in keys:
            v = values.pop(key, 0)
            field = digits(v+5*10**9) if v else "0"
            assert (v and len(field) == 6) or (v == 0 and field == "0")
            z += field
        assert not values
    assert len(z) == 8475
    mix = json.loads((src / "gap162/source/v1/mix.json").read_text())
    assert mix[:3] == [["small",1000002],["r2199",543023126],["r2760",977463153106]]
    for bins,share in mix[3:]:
        assert 1 <= len(bins) <= 4 and 0 < share < 62**6
        if len(bins) == 1:
            assert 0 <= bins[0] < 62**2
            z += digits(bins[0], 2)
        else:
            assert all(20 <= t < 82 for t in bins)
            z += "".join(digits(t-20) for t in bins)
        z += digits(share, 6)
    assert len(z) == 11315
    return z


def blocks():
    blocks = json.loads((src / "team/J3/lower/bare35seed.json").read_text())
    w = ""
    for (end,q,weights), j in zip(blocks, (*range(3192,3272), *range(3276,3478)), strict=True):
        assert end == j and 0 <= q < 62**9 and len(weights) == 82
        w += digits(q, 9)
        for weight, entries in groupby(weights):
            copies = len(list(entries))-1
            field = digits(weight)
            assert 1 <= len(field) <= 9
            w += digits(len(field)) + field
            if copies:
                w += "0" + digits(copies, 2)
    assert len(w) == 86962, len(w)
    return w


def compare(label, encoded, tex, pdf):
    fields = [encoded[i:i+104] for i in range(0,len(encoded),104)]
    expected = []
    for i,field in enumerate(fields,1):
        residue = sum(alphabet.index(c)*pow(62,j,65521) for j,c in enumerate(reversed(field)))%65521
        expected.append(f"{label}{i:03} {field} {residue:05}")
    for text in (tex,pdf):
        actual = re.findall(r"^"+label+r"[0-9]{3}\s+[A-Za-z0-9]+\s+[0-9]{5}(?=\s|$)",text,re.M)
        assert [" ".join(s.split()) for s in actual] == expected, (label,len(actual))
    print(label,len(fields),"rows",len(encoded),"digits SHA256",sha256(encoded.encode()).hexdigest())


def profiles(tex,pdf):
    rows = iter((src / "team/H32/hat35.dat").read_text().splitlines())
    assert next(rows) == "1000000000000000 23680632001327476 12950966720631120"
    for k,n in (("F",202),("U",180)):
        assert int(next(rows)) == n
        expected = [[f"{k}{j+1:03}",*next(rows).split()] for j in range(n)]
        for text in (tex,pdf):
            actual = re.findall(r"^"+k+r"[0-9]{3}"+r"\s+-?[0-9]+"*5+r"(?=\s|$)",text,re.M)
            assert [s.split() for s in actual] == expected, k
    assert next(rows,None) is None
    print("All 382 profile rows match in both versions")


if __name__ == "__main__":
    tex = (base/"manuscript/chapters/data.tex").read_text()
    with pymupdf.open(base/"manuscript/prime-gaps.pdf") as doc:
        assert doc.is_pdf and not doc.is_encrypted and not doc.embfile_count()
        pdf = "\n".join(page.get_text() for page in doc)
    profiles(tex,pdf)
    for k,raw in (("Z",signed()),("W",blocks())):
        compare(k,raw,tex,pdf)
        bad = raw[:-1] + ("1" if raw[-1]=="0" else "0")
        try:
            compare(k,bad,tex,pdf)
        except AssertionError:
            continue
        raise AssertionError("altered final field passed")
    print("Both single-digit mutations were rejected")
