# Independent calculation from the manuscript by Claude Fable 5.2.
# Integration adds failure checks. This is a numerical test, not a review verdict.
# Independent recomputation of the five "full prices" of costs.tex (costs:full),
# written from the manuscript text (costs.tex, signed.tex, data.tex, specification.tex)
# at head 1b2ec8f7. Shares no code with the repository.
import sys, re, math
from fractions import Fraction as Fr
from math import comb, factorial
from itertools import combinations, product
from collections import Counter

ALPH = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
VAL = {c: i for i, c in enumerate(ALPH)}

def read_table(tex, prefix):
    rows = {}
    for line in tex.splitlines():
        m = re.fullmatch(prefix + r"(\d+) (\S+) (\d{5})", line.strip())
        if m:
            field = m.group(2)
            v = 0
            for ch in field:
                v = (62 * v + VAL[ch]) % 65521
            assert v == int(m.group(3)), ("residue", m.group(1))
            assert int(m.group(1)) not in rows
            rows[int(m.group(1))] = field
    assert sorted(rows) == list(range(1, len(rows) + 1))
    return "".join(rows[i] for i in sorted(rows))

def num(s):
    v = 0
    for ch in s:
        v = 62 * v + VAL[ch]
    return v

ROWS = {  # a', z', r' in units of 1/200 (specification.tex table)
    "C1": (86, 44, 54), "C2": (87, 42, 52), "C3": (88, 40, 48),
    "C4": (90, 37, 0), "C5": (93, 32, 0)}
STARTS = {"C1": 1, "C2": 686, "C3": 1607, "C4": 2464, "C5": 4020, "mix": 8476}
B52 = 2 ** 52

def keys_for(a, z, r):
    m = 200 - 2 * a
    ks = []
    if r:
        ks += list(range(1 - r, -m + 1))
    ks.append(0)
    lo, hi = m // 4, (a - 1) // 4
    for d in (1, 2, 3, 4):
        def rec(prefix, start):
            if len(prefix) == d:
                q = [max(m, 4 * b) for b in prefix]
                drop = max([0] + [x for x in q if x < z])
                if sum(q) - drop < a:
                    ks.append(d * B52 + sum(b * 128 ** (d - 1 - i) for i, b in enumerate(prefix)))
                return
            for b in range(start, hi + 1):
                rec(prefix + [b], b)
        rec([], lo)
    for d in range(5, 1 + (a - 1) // m + 1):
        ks.append(d * B52)
    return ks

def read_coeffs(Z, row):
    a, z, r = ROWS[row]
    pos = STARTS[row] - 1
    c = {}
    ks = keys_for(a, z, r)
    for k in ks:
        if Z[pos] == "0":
            pos += 1
            val = 0
        else:
            val = num(Z[pos:pos + 6]) - 5 * 10 ** 9
            pos += 6
        assert k not in c
        c[k] = val
    return c, pos, len(ks), sum(1 for v in c.values() if v)

def read_mixture(Z):
    pos = STARTS["mix"] - 1
    ranks = [1, 2, 1, 2, 3, 1, 2, 3, 2, 3, 2, 3, 4, 2, 3, 4]
    lens = [34, 87, 1, 26, 2, 1, 32, 29, 22, 34, 5, 19, 1, 2, 6, 34]
    marked = {}
    for d, L in zip(ranks, lens):
        for _ in range(L):
            if d == 1:
                bins = (num(Z[pos:pos + 2]),)
                pos += 2
            else:
                bins = tuple(VAL[ch] + 20 for ch in Z[pos:pos + d])
                pos += d
            share = num(Z[pos:pos + 6])
            pos += 6
            assert share > 0 and bins == tuple(sorted(bins)) and bins not in marked and min(bins) >= 20
            marked[bins] = share
    return marked, pos

UNMARKED = {999: 1000002, 2199: 543023126, 2760: 977463153106}

def setup_mixture(marked):
    comps = {}
    radii = set(UNMARKED)
    for J, share in marked.items():
        t = min(999, 2760 - sum(25 * (j + 1) for j in J))
        assert t > 0
        LJ = math.prod(J) * math.prod(factorial(v) for v in Counter(J).values())
        comps[J] = (t, share, LJ)
        radii.add(t)
    ell = math.lcm(*radii)
    Wtot = ell * (sum(UNMARKED.values()) + sum(marked.values()))
    return comps, ell, Wtot

def submultisets(cnt):
    """yield (dict value->count chosen, number of position subsets)"""
    vals = sorted(cnt)
    for choice in product(*[range(cnt[v] + 1) for v in vals]):
        ways = 1
        for v, c in zip(vals, choice):
            ways *= comb(cnt[v], c)
        yield vals, choice, ways

def K0(q, comps, ell, Wtot):
    """exact K_0 on the bin list q (tuple, possibly empty) per (costs:Kzero)"""
    n = len(q)
    w = 0
    S = sum(q)
    for t, share in UNMARKED.items():
        b = c = 0
        for k in range(0, min(3, n) + 1):
            for A in combinations(range(n), k):
                s = sum(q[i] for i in A)
                lo = max(0, t - 50 * (s + k))
                hi = max(0, t - 50 * s)
                if k % 2 == 0:
                    b += lo; c += hi
                else:
                    b -= hi; c -= lo
        if t == 2760 and n:
            b += 50 * max(0, 200 - S - sum(1 for x in q if x >= 55))
        sq = max(0, b, -c) ** 2
        w += share * (ell // t) * sq
    if n:
        cnt = Counter(q)
        for vals, choice, ways in submultisets(cnt):
            k = sum(choice)
            if not 1 <= k <= 4:
                continue
            J = tuple(v for v, c in zip(vals, choice) for _ in range(c))
            if J not in comps:
                continue
            t, share, LJ = comps[J]
            # cofactor: remaining positions
            rem = sum(max(0, t - 50 * v) * (cnt[v] - c) for v, c in zip(vals, choice))
            sq = max(0, t - rem) ** 2
            w += ways * share * (ell // t) * LJ * sq
    return Fr(124 * w + 699 * Wtot, 125 * 10000 * Wtot)

def E(n, H):
    if H <= 0:
        return 0
    return sum((-1) ** i * comb(n, i) * (H - i) ** (n - 1) for i in range(0, H))

def mass(q, a0):
    n = len(q)
    H = 200 - sum(q)
    qs = min(q)
    m = 2 * (qs + 1)
    cnt = Counter(q)
    pair = any(q[i] + q[j] == a0 - 1 for i in range(n) for j in range(i + 1, n))
    g = (n - H) * E(n - 1, H - 1) if pair else 0
    br = E(n, H) * (1 - (1 - Fr(H, m)) * Fr(H, n) * sum(Fr(1, x + 1) for x in q)) - g * (1 - Fr(H, qs))
    return Fr(200, factorial(n - 1) * math.prod(q) * math.prod(factorial(v) for v in cnt.values())) * br

def signed_sum(q, a0, z0, r0, c):
    """V in units of 1e-9 on the bin list q (signed.tex, costs:price)"""
    n = len(q)
    cnt = Counter(q)
    V = 0
    for vals, choice, ways in submultisets(cnt):
        sub = [v for v, k in zip(vals, choice) for _ in range(k)]
        d = len(sub)
        v = sum(sub)
        ok = v < a0
        if not ok:
            el = [x for x in sub if x < z0]
            if el and v - max(el) < a0:
                ok = True
        if ok:
            key = d * B52 + (sum((x // 4) * 128 ** (d - 1 - i) for i, x in enumerate(sub)) if d <= 4 else 0)
            V += ways * c[key]
    if r0:
        tot = sum(q)
        for i in range(n):
            if q[i] < r0:
                rest = q[:i] + q[i + 1:]
                rs = tot - q[i]
                cr = Counter(rest)
                divs = 0
                for vals, choice, ways in submultisets(cr):
                    k = sum(choice)
                    if k == 0 or k == len(rest):
                        continue
                    s = sum(v * kk for v, kk in zip(vals, choice))
                    if s < a0 and rs - s < a0:
                        divs += ways
                assert divs % 2 == 0
                V += (divs // 2) * c[-q[i]]
    return V

def lists(a0):
    rho = 200 - 2 * a0
    out = []
    for n in range(2, 199 // rho + 1):
        def rec(prefix, pairs, R, d):
            if d == 0:
                H = R
                if not 1 <= H <= n - 1:
                    return
                for (v, k) in pairs:
                    if (v < a0) != (200 - H - v >= a0):
                        return
                out.append(tuple(prefix))
                return
            lo = prefix[-1] if prefix else rho
            for qn in range(lo, (R - 1) // d + 1):
                new = set(pairs)
                bad = False
                for (v, k) in pairs:
                    v2, k2 = v + qn, k + 1
                    if v2 >= a0 and not (v2 + k2 > 200 - a0):
                        bad = True
                        break
                    new.add((v2, k2))
                if bad:
                    continue
                rec(prefix + [qn], new, R - qn, d - 1)
        rec([], {(0, 0)}, 200, n)
    return out

def ceil_dec(x, b):
    s = x * 10 ** b
    return Fr(-((-s.numerator) // s.denominator), 10 ** b)

def main():
    tex = open(sys.argv[1], encoding="utf-8").read()
    assert __debug__ and sys.argv[2:] == list(ROWS)
    Z = read_table(tex, "Z")
    assert len(Z) == 11315
    print("Z digits", len(Z))
    marked, endpos = read_mixture(Z)
    print("marked components", len(marked), "end position", endpos, "first", next(iter(marked.items())))
    assert len(marked)==335 and endpos==len(Z) and next(iter(marked.items()))==((49,),10)
    assert sum(marked.values())+sum(UNMARKED.values())==999999999998
    comps, ell, Wtot = setup_mixture(marked)
    kend = K0((), comps, ell, Wtot)
    print("terminal 1e18*d_end", ceil_dec(1 / kend, 18) * 10 ** 18)
    assert ceil_dec(1 / kend, 18) * 10 ** 18 == 3727180159415918365
    expected = {
        "C1": (150, 107, 685, 2990, 550808538222859167),
        "C2": (226, 139, 1606, 4607, 625344697068963665),
        "C3": (197, 132, 2463, 7480, 803723422765155538),
        "C4": (346, 242, 4019, 21963, 1065134067272878168),
        "C5": (816, 728, 8475, 168233, 1335845685298959493)}
    for row in sys.argv[2:]:
        a0, z0, r0 = ROWS[row]
        c, pos, nk, nz = read_coeffs(Z, row)
        print(row, "keys", nk, "nonzero", nz, "ends at digit", pos, flush=True)
        L = lists(a0)
        # prime: empty list, V=1, u = 1 - c(0)*1e-9
        total = ceil_dec((1 - Fr(c[0], 10 ** 9)) ** 2 / kend, 38)
        for q in L:
            V = signed_sum(q, a0, z0, r0, c)
            if V == 0:
                continue
            term = mass(q, a0) * Fr(V * V, 10 ** 18) / K0(q, comps, ell, Wtot)
            total += ceil_dec(term, 38)
        assert (nk,nz,pos,len(L)+1,ceil_dec(total,18)*10**18) == expected[row]
        print(row, "lists incl. prime", len(L) + 1, "1e18*price", ceil_dec(total, 18) * 10 ** 18, flush=True)

main()
