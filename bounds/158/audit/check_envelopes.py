"""Supplement the two immutable historical guards with the printed constants."""
from contextlib import contextmanager
from fractions import Fraction as Q
from itertools import accumulate
from math import ceil
from pathlib import Path
import runpy
import os
import re

team = Path(__file__).resolve().parents[1] / "computations/team"


@contextmanager
def chdir(path):
    old = Path.cwd()
    try:
        os.chdir(path)
        yield
    finally:
        os.chdir(old)


def prefixes():
    # Reuse the frozen row and share checks, but do not use their conclusion
    # about the envelope. The historical A measured volume before density.
    with chdir(team / "H42/review158v1"):
        data = runpy.run_path("guards.py")
    levels = data["levels"]
    # freshrows.json supplies levels here. Its old a-values are not the trial.
    spec = (team.parents[1]/"manuscript/specification.tex").read_text(encoding="utf8")
    printed = []
    for start in range(1,82,9):
        label = str(start)+r"\!-\!"+str(start+8)
        row, = [s for s in spec.splitlines() if s.startswith(label+"&")]
        assert row.endswith(r"\\")
        cells = row[:-2].split("&")[1:]
        assert len(cells)==9 and all(re.fullmatch(r"[0-9]{6}",s) for s in cells)
        printed.extend(map(int,cells))
    assert printed == [4*t-1700000-data["opt"](t,2) for t in levels[1:82]]
    print("All 81 optimized thresholds match specification.tex")
    masses = []
    previous = Q(0)
    for threshold, volume in zip(printed, data["A"], strict=True):
        d = Q(threshold - 400000, 10**6)
        mass = Q(3300*625, 720) * (d**4 - previous**4)
        assert d > previous and mass == 3300 * volume
        masses.append(mass)
        previous = d
    assert masses[0] == Q(3300*625, 720)*Q(74,10**6)**4 > 0
    # Accumulate upward multiples of 10^-48. Suffix denominators are exact.
    # The parallel sum increases with the cumulative annular charge.
    scale = 10**48
    costs = [0]*3189
    plan, fees = data["plan"], data["fees"]
    for i, (end, q, weights) in enumerate(plan):
        shares = [Q(w, sum(weights)) for w in weights]
        tail = shares.pop()
        assert tail > 0 and shares[-1] > 0
        suffix = list(accumulate(w/j for w,j in
                                 zip(shares[::-1], data["J"][::-1], strict=True)))
        charges = []
        running = 0
        for mass, v in zip(masses, reversed(suffix), strict=True):
            running += ceil(scale * mass / v)
            charges.append(1 / (Q(scale, running) + tail/fees[0]))
        charges.extend(fee/tail for fee in fees)
        rho = Q(10**13, q)
        if i+1 < len(plan):
            rho -= Q(10**13, plan[i+1][1])
        cuts = [min(3189, max(0, t*3477//286600-end)) for t in levels + [10**6]]
        assert rho > 0 and cuts[-1] == 3189
        for lo, hi, fee in zip(cuts[:-1], cuts[1:], charges, strict=True):
            charge = ceil(scale*rho*fee)
            for shell in range(lo, hi):
                costs[shell] += charge
    prices = data["prices"]
    for cost, (p,q) in zip(costs, prices[:3189], strict=True):
        assert q == 0 and 0 < p and (scale+cost)*p <= scale*10**15
    assert prices[3189] == [0,0] and len(prices) == 3477
    # The frozen checks compare every later pair with the prefix record.
    print("Density 3300 applied to all 81 annuli. All 3477 price pairs passed.")


def small_cuts():
    with chdir(team / "H32/gap158-v1/sources/team/H14"):
        data = runpy.run_path("gap-vtiny.py")
    assert data["m0"] < Q("1.008723") and data["ex"] < 2229403728
    upper = 0
    for start, length, bound in [(0,7,226181), (7,8,206984), (15,10,187316), (25,306,166003)]:
        radius = Q(7,1000) / Q(41,40)**start
        assert data["M"](data["up"](radius)) < Q(bound,10**6)
        upper += length * Q(bound,10**6)**33
    assert data["sg"] <= upper
    factor = 10**6 * 35**2 * Q(105,1000) * 2229403728 * upper * Q("1.008723")
    for bound, limit in ((Q(42,10), Q(20,1000)), (Q(21,10), Q(5,1000))):
        value = factor * bound**2
        assert 0 < value < limit
        print("Small cut", float(value), "ppm below", limit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    prefixes()
    small_cuts()
