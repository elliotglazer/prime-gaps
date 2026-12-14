"""Independent arithmetic checks for selected claims in the 158 manuscript.
Run with Python 3.10+ and SymPy. These checks transcribe formulas from
the text. They cannot detect every change in that text.
"""
from fractions import Fraction as F
from pathlib import Path
from math import ceil, gcd, prod
from itertools import combinations, product
import re
import sympy as sym
if not __debug__:
    raise RuntimeError("run with assertions enabled")
root = Path(__file__).resolve().parents[1] / "."
d = root / "manuscript"
s=(d/'opening.tex').read_text(encoding="utf8")
A=list(map(int,re.findall(r'\d+',s.split(r'\mathcal H=\{&')[1].split(r'\}')[0])))
pr=list(sym.primerange(2,36))
assert len(A)==len(set(A))==35 and max(A)-min(A)==158
assert all(a not in {x%p for x in A} for a,p in zip([1,1,4,3,5,1,7,9,11,5,7],pr,strict=True))
f,u,b,c,v=sym.symbols('f u b c v')
r = f-u
g = f-b
z = u-c
H=2*g*z-z**2
D=(g-v*r)**2+(v*f-(c-b))**2+b**2
assert sym.expand(D-H-(v*f-(g-z))**2-(v*r+b)**2-(c-b)**2)==0
assert sym.expand(D-(f-v*r)**2-(v*f)**2-(b-c)**2-2*b**2+2*b*f-2*b*v*r-2*(b-c)*v*f)==0
print('35 shifts and missing residues, both square identities verified')
sp=(d/'specification.tex').read_text(encoding="utf8")
a=[int(t) for row in sp.splitlines() if r'\!-\!' in row for t in re.findall(r'&(\d{6})',row)]
assert len(a)==81
for i, printed in enumerate(a, 1):
    level, rem = divmod(286600*(6379+i), 3477)
    level += bool(rem)
    assert printed == max(4*level-1703474, (204*level-88499276)//47+1)
fails = []
hyb = []
for i,A in enumerate(a,1):
    t=ceil(F(286600*(6379+i),3477))+2
    m=F(3*A-1000000,2)
    y=2*(t-2)-1000000+10
    assert y-2>2*t-1000000
    direct=(1000000-y-F(3*t,2)-m,1000000-3*y-t-2*m)
    if min(direct)<=0:
        fails.append(i)
        s=max(0,min(y,(2*m-y)/3))
        alt=(direct[0]+F(s,8),F(1000000-t-m,2)-F(3*y,4))
        assert min(alt)>0
        hyb.append(alt)
        if i==74:
            print('S74 direct',direct)
assert fails==list(range(74,82))
print('direct failures',fails,'last hybrid margins',hyb[-1])
Y = F('.2866')
X = Y*3189/3477
p=root / ('computations/team/H32/gap158-v1/sources/team/J3/lower/lean/hat35prices.dat')
pq=[(F(int(a),10**15),F(int(b),10**13)) for a,b in (x.split() for x in p.read_text(encoding="utf8").splitlines())]
assert len(pq) == 3477
dp=max((F('.694')*(35*X-33*max(F('.2133'),j*Y/3477))+35*(X-j*Y/3477)*(1/c-1),j+1) for j,(c,q) in enumerate(pq[:3189]))
dq=max((35*(Y-j*Y/3477)*q,j+1) for j,(c,q) in enumerate(pq))
print('Dp,Dq',[(j,ceil(10**9*x)) for x,j in (dp,dq)])
assert dp[0]<F('1.50') and dq[0]<F('1.216') and 35*Y*F('3.556')/34<F('1.05')
assert 4*35*Y*F('10.77')*F('21.5')<F('96.390')**2 and 4*35*X*F('10.891')*F('.432')<F('13.159')**2
loss=F('96.390')+F('13.159')+F('14.216')*F('10.77')+F('1.50')*F('10.891')+F('27.05')*F('7.704')
base=F('2.012994362800713')-F('.999841951705476')-F('.004432511121075')-F('1.017585934515339')-F('6.78e-9')-F('0.223e-6')
gain=2*(F('.00995429787405')-F('5e-8'))-F(26,25)*(F('.00732249973749')+F('1.1e-8'))-F(14,13)*(F('.00237086570029')+F('1.1e-8'))-F('.000130')
print('ppm',float(base*10**6),float(gain*10**6),float(loss),float((base+gain)*10**6-loss))
assert loss<F('487.386') and base>F('-.008867') and gain>F('.0096')


# Hybrid 156–207. Include shared powers, modulus 1 and removed nonunits.
attacks = 0
for i, j, k, l in product(range(1, 13), repeat=4):
    a13, a42 = gcd(i, k), gcd(l, j)
    a12, a43 = gcd(i // a13, j // a42), gcd(l // a42, k // a13)
    common = gcd(i*l, j*k)
    assert common == a13*a42*a12*a43
    u1, u2, u3, u4 = i//(a13*a12), j//(a42*a12), k//(a13*a43), l//(a42*a43)
    assert gcd(u1*u4, u2*u3) == 1
    assert F(k, i)**3*F(l, j) == F(u3, u1)**3*F(a43, a12)**4*F(u4, u2)
    assert k*l**3 == a13*a42**3*a43**4*u3*u4**3
    for modulus in (1, 2, 3, 4, 6, 7, 9, 11):
        reduced = gcd(u1*u2*u3*u4, modulus) == 1
        original = gcd(i*j*k*l, modulus) == 1
        assert original == (reduced and gcd(common, modulus) == 1)
        attacks += reduced and not original
assert attacks > 0
print("Hybrid unit-mask counterexamples if omitted", attacks)

# Bilinear 409–565. Use the printed thresholds directly, without the optimizer.
rows = [(525858,399999)] + [(ceil(Y*(6379+i)*10**6/3477), v)
                             for i,v in enumerate(a, 1)]
rows.extend([(532888,429998), (534040,434998), (535192,439998)])
margins = []
for i, (t, v) in enumerate(rows):
    A = 4*t-1700000-v
    e, z, y, h = 5*A+68, t+2-525000, v-400000, 2*t-1000000
    inc, xi, G = [ceil(k*(e+1)) for k in (F(1,5), F(2,5), F(2,3))]
    q = 400000+8*(z-2)-2*(y+inc)-xi-G
    U = 99998-ceil(F(G,10))
    b, c = [99988-ceil(F(k*e,5)) for k in (2,7)]
    lo, hi = t-v-inc, t-v+4
    w = min(83299, max(F(179800,3), 179800-2*h+1))
    fit = (b-w-3, lo-3-b, c-h-9, lo-w+h-4-c) if i < 82 else (
        b-h-9, h+lo-4-b, c-hi-h-11+b, 2*lo+h-b-4-c)
    margins.append((100000-2*(A+8)-12, q-200000-8*z-12,
                    min(5*(99999-b)-2*e, 5*(99999-c)-7*e), U-4*e,
                    q-b-c-8*e, b+c-4-8*z-2*y-12-8*e, min(fit)))
bounds = [min(col) for col in zip(*margins)][:6]
bounds.extend(min(x[-1] for x in group) for group in (margins[:82],margins[82:]))
print("Bilinear minima", bounds)
assert all(x >= y for x,y in zip(bounds, [93024,114227,59,29083,73280,1,5966,17185], strict=True))
assert [i for i,row in enumerate(margins) if row[5] == 1] == [18,79]
for (t, a0), row in zip(rows, margins, strict=True):
    assert row[5] == 88499276 - 204*t + 47*a0 > 0
    assert row[2] == 59

# Costs 293–337. Entire positive-part grid, integer ceiling on each cell.
m = 80
def vertex(i,j):
    def kink(t):
        return max(20*t-2*m, -25*t-20*m)
    return max(0,48*m*m+kink(i)*(i+4*j)+kink(j)*(j+4*i))

def factor(i,j):
    return ceil(F(10**6*(2500*m)**2*2500,(500*m+33*i)*(500*m+33*j)*157))

cells = start = end = 0
for i in range(-4*m, ceil(F(8*m,3))):
    for j in range(i, ceil(F(8*m,3))):
        if i+j < 2*m and i+j+2 > -3*m and 2*j-i-1 < 6*m:
            cells += 1
            weight = (1+(i<j))*(50+sum(vertex(i+x,j+y) for x,y in product(range(2),repeat=2)))
            start += weight*factor(0,0)
            end += weight*factor(i,j)
totals = cells,ceil(F(start,640*m**4)),ceil(F(end,640*m**4))
print("Polygon endpoints", totals)
assert totals == (67067,1227051379,1199865840)

# Kernel 82–144. Keep indexed choices even for equal rates.
def transform(rates):
    x,y,u,v = rates
    A,B = (x+y)/2,(u+v)/2
    M = A+B
    area = lines = 0
    for i,j in product((x,y),(u,v)):
        l,r,z = A+j,B+i,i+j
        area += (1/(2*l*j*B**2)+(5/(16*M)+1/(2*B))/(l*M*B)
                 +1/(4*l*M**2*A)+(1/(4*M)+1/(2*B))/(r*M*B)
                 +3/(16*r*M**2*A))/(4*z)
        lines += (1/A+1/B-1/l-1/r)/(16*M**3*4*z)
    W = sum(rates)
    target = prod(W-i for i in rates)/(u*v*W*prod(i+j for i,j in combinations(rates,2)))
    assert area+lines == target
    assert area != target  # deleting the singular measures must fail

points = 0
for i,j,k in combinations(range(1,15),3):
    transform(tuple(map(F, (i,j-i,k-j,15-k))))
    points += 1
assert points == 364
print("Laplace identities and negative controls",points)

# Preserve the archived programs and enforce the corrected thresholds in CI.
if __name__ == "__main__":
    from check_envelopes import prefixes, small_cuts
    from review_inputs import check
    check()
    prefixes()
    small_cuts()
