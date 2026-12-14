"""Recompute C1–C5 and the corrected terminal input to the 158 recurrence.

Use the 162 enumeration library only. Its command-line terminal calculation,
level schedule and profile optimizer do not enter the 158 proof.
"""
import os
from fractions import Fraction
from math import ceil
from pathlib import Path
import re
import sys

if not __debug__:
    raise RuntimeError("assertions required")

bounds = Path(__file__).resolve().parents[1]
chapters = bounds / "manuscript/chapters"
evidence = bounds / "computations"
lib = bounds / "enumeration"
for name, path in (
    ("rows.json", "gap162/source/v1/rows.json"),
    ("mix.json", "team/H32/gap158-v1/sources/gap162/source/v1/mix.json"),
):
    assert (lib / name).read_bytes() == (evidence / path).read_bytes()

# The library reads two relative filenames on import.
before = Path.cwd()
try:
    sys.path.insert(0, str(lib))
    os.chdir(lib)
    import integer as bins
finally:
    os.chdir(before)
    sys.path.pop(0)

costs = (chapters / "costs.tex").read_text(encoding="utf8")
prices = (chapters / "prices.tex").read_text(encoding="utf8")
def table(source, anchor, start, end):
    assert source.count(anchor)==1
    body=source.split(anchor)[1].split(start,1)[1].split(end,1)[0]
    return [[cell.strip() for cell in line.split("&")] for line in body.split(r"\\") if line.strip()]

costs_rows=table(costs, r"$10^{18}$ times full price", r"\midrule", r"\bottomrule")
adj_rows=table(prices, r"i&10^{18}d_i&i&10^{18}d_i", r"\hline", r"\end{array}")
assert [label for label,_,_ in costs_rows] == [r"$\mathrm C_"+str(i)+"$" for i in range(1,6)]+["Terminal"]
assert costs_rows[-1][1]=="1"
pairs=[pair for a,b,c,d in adj_rows for pair in [(a,b),(c,d)]]
assert [index for index,_ in pairs]==["1","4","2","5","3","6"]
def price(token):
    assert re.fullmatch(r"[1-9][0-9]{17,18}",token)
    return int(token)
expected=[price(s) for _,_,s in costs_rows]
adjusted=[price(s) for _,s in sorted(pairs)]
assert [(a,z,r) for a,z,r,_ in bins.rows] == [
    (86,44,54), (87,42,52), (88,40,48), (90,37,0), (93,32,0)]

# Reconcile the descent recurrence with the excluded-volume formula.
for n in range(3, 199//14+1):
    for h in range(1,n):
        assert bins.cut(n,h) == (n-h)*bins.vol(n-1,h-1)

original_boxes = bins.boxes
def checked_boxes(n, a):
    global count
    for item in original_boxes(n,a):
        count += 1
        yield item

bins.boxes = checked_boxes
for i,row in enumerate(bins.rows):
    count = 1  # prime
    value = bins.price(row)
    assert value == expected[i] == adjusted[i]
    assert costs_rows[i][1]==str(count)

def moment(j):
    return (124 * sum(weight * Fraction(r,10000)**j for weight,r in
                      zip(bins.mult,bins.radii,strict=True)) /
            sum(bins.coeff.values()) + Fraction(699,10000)**j) / 125

first = moment(1)
assert first == Fraction(bins.kernel(()),bins.D)
assert ceil(10**18 / first) == expected[5]
assert ceil(10**18 * (first-moment(2))/first**2) == adjusted[5]
print("Full and corrected terminal", expected[5], adjusted[5])
