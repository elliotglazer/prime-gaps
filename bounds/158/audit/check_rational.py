"""Finite falsification checks for Appendix D. These do not certify the estimates."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd, prod

assert __debug__


@cache
def divisors(n):
    return tuple(i for i in range(1, n + 1) if n % i == 0)


@cache
def primes(n):
    return tuple(p for p in divisors(n) if len(divisors(p)) == 2)


@cache
def mu(n):
    return 0 if any(n % (p*p) == 0 for p in primes(n)) else (-1)**len(primes(n))


@cache
def units(m):
    return tuple(x for x in range(m) if gcd(x, m) == 1)


def phi(m):
    return len(units(m))


@cache
def characters(m):
    """Extend homomorphisms one generator at a time. Values are turns modulo one."""
    rows = [{1 % m: F(0)}]
    for a in units(m):
        if a in rows[0]:
            continue
        w, order = a, 1
        while w not in rows[0]:
            w, order = w*a % m, order + 1
        rows = [{x*pow(a, j, m) % m: (v + j*(row[w]+i)/order) % 1
                 for x, v in row.items() for j in range(order)}
                for row in rows for i in range(order)]
    assert len({tuple(row[x] for x in units(m)) for row in rows}) == phi(m)
    assert all(row[x*y % m] == (row[x]+row[y]) % 1
               for row in rows for x in units(m) for y in units(m))
    return rows


def conductor(m, row):
    # Test actual descent by grouping *all* unit values on each residue class.
    for d in divisors(m):
        if len({(x % d, row[x]) for x in units(m)}) == phi(d):
            return d
    raise AssertionError(m)


def local():
    tests = pairs = 0
    for p, bound in [(2, 5), (3, 3), (5, 2), (7, 1)]:
        powers = [p**i for i in range(bound+1)]
        primitive = {}
        for m in powers:
            primitive[m] = []
            for row in characters(m):
                f = conductor(m, row)
                if f == m:
                    primitive[m].append(row)
                indicator = 0
                for d in divisors(m):
                    kernel = [x for x in units(m) if (x-1) % (m//d) == 0]
                    angles = Counter(row[x] for x in kernel)
                    size = len(angles)
                    assert angles == {F(i, size): len(kernel)//size for i in range(size)}
                    # A complete set of roots has mean zero unless its size is one.
                    indicator += mu(d)*(size == 1)
                assert indicator == (f == m)
                tests += 1
        for a, b in product(powers, repeat=2):
            m = max(a, b)
            for one, two in product(primitive[a], primitive[b]):
                row = {x: (one[x % a]-two[x % b]) % 1 for x in units(m)}
                c = conductor(m, row)
                if a != b:
                    assert c == m
                d = m if c == 1 else 1
                small = {x % c: row[x] for x in units(m)}
                for x in range(m):
                    lifted = small.get(x % c) if gcd(x, d) == 1 else None
                    assert row.get(x) == lifted
                pairs += 1
    print("Conductor detectors", tests, "local quotient and mask tests", pairs)


@cache
def primitive_sum(s, x, z):
    """Exact primitive character sum via subtraction of all proper lifts."""
    if gcd(s, x*z) != 1:
        return 0
    return phi(s)*((x-z) % s == 0) - sum(
        primitive_sum(d, x, z) for d in divisors(s) if d != s)


def supported_part(n, g):
    c = gcd(n, g)
    while c > 1:
        n //= c
        c = gcd(n, g)
    return n


def factor(s, n):
    return prod(F(p, p-1) for p in primes(n) if s % p)


def complementary():
    count = mixed = fractional = 0
    for k, g in product(range(1, 6), range(1, 9)):
        if gcd(k, g) != 1:
            continue
        for x, z in product(range(1, 29), range(1, 23)):
            if x == z or gcd(x, z) != 1 or gcd(x*z, k) != 1:
                continue
            m = abs(x-z)
            # Regard w_1 as an arbitrary weight on q >= 1, so compare coefficients.
            direct = {q: 1 for q in range(1, m//k+1)
                      if m % (q*k) == 0 and gcd(q, g) == 1}
            switched = defaultdict(F)
            for l in range(1, m//k+1):
                q = F(m, k*l)
                reduced = supported_part(l, k)
                r = l//reduced
                sn = supported_part(reduced, g)
                a = reduced//sn
                for d in divisors(g):
                    K = k*r*d*a
                    if gcd(K, x*z) != 1 or m % K:
                        continue
                    for s in divisors(sn):
                        n = sn//s
                        if gcd(n, k*g*x*z) != 1:
                            continue
                        assert factor(s, n)/F(n) == F(phi(s), phi(sn))
                        val = F(mu(d)*primitive_sum(s, x, z), phi(s)*n)*factor(s, n)
                        switched[q] += val
                        mixed += bool(val and gcd(n, s) > 1)
                        fractional += bool(val and q.denominator > 1)
            assert direct == {q: v for q, v in switched.items() if v}
            count += 1
    assert mixed > 0 and fractional > 0
    print("Divisor switches", count, "shared-prime terms", mixed,
          "terms at nonintegral q", fractional)


def residues():
    total = sensitive = diagonal = 0
    for k, g in product(range(1, 6), range(1, 10)):
        if gcd(k, g) > 1:
            continue
        for j, (x, z) in product(range(1, 14), [(1, 1), (1, 13), (11, 5), (13, 25)]):
            if gcd(k, x*z) != 1:
                continue
            low, common, wrong = F(0), F(0), F(0)
            for r in range(1, j+1):
                if supported_part(r, k) != 1:
                    continue
                for s in range(1, j//r+1):
                    if gcd(s, k*g*x*z) != 1:
                        continue
                    # Omit the common Qk, w-hat and the universal Euler product.
                    c = prod(F(p*(p-1), p*(p-1)+1) for p in primes(s))
                    c *= prod(F((p-1)**2, p*(p-1)+1) for p in primes(k*g*x*z))
                    c *= F(primitive_sum(s, x, z), phi(s))
                    if (x-z) % (k*r) == 0:
                        low += c
                    for a in range(1, j//(r*s)+1):
                        if supported_part(a, g) != 1:
                            continue
                        for d in divisors(g):
                            K = k*r*d*a
                            if (x-z) % K or gcd(K, x*z) != 1:
                                continue
                            if r*s*d*a <= j:
                                common += mu(d)*c
                            wrong += mu(d)*c  # intentionally omit d in the cutoff
            assert common == low
            sensitive += wrong != low
            diagonal += x == z
            total += 1
    assert sensitive and diagonal
    print("Residue identities", total, "diagonal", diagonal,
          "failed after dropping d", sensitive)


def overlap():
    count = 0
    for k, n1, n2 in product([1, 2, 6, 15], range(1, 28), range(1, 28)):
        def delta(p):
            return F(1-F(1, p**2), 1+F(1, p**2*(p-1)))

        def weight(n):
            return prod(delta(p) for p in primes(n) if k % p)

        correction = sum(prod(1/delta(p)-1 for p in primes(e))
                         for e in divisors(gcd(n1, n2)) if gcd(e, k) == 1 and mu(e))
        assert weight(n1*n2) == weight(n1)*weight(n2)*correction
        count += 1
    print("Shared-prime Euler factors", count)


if __name__ == "__main__":
    local()
    complementary()
    residues()
    overlap()
