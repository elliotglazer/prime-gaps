"""Independent weighted profile norms from Appendix knots. Run with assertions."""
from pathlib import Path
from fractions import Fraction as F
from bisect import bisect_right
from math import isqrt
import re
assert __debug__
root=Path(__file__).resolve().parent.parent/'.'
tex=(root/'manuscript/chapters/data.tex').read_text()
D=10**15
def read(letter,n):
    rows=[line.split() for line in tex.splitlines() if re.match('^'+letter+r'\d{3}\s',line)]
    assert [l[0] for l in rows]==[f'{letter}{i+1:03}' for i in range(n)]
    assert all(len(l)==6 for l in rows)
    A=[tuple(map(int,l[1:])) for l in rows]
    assert all(x[0]<y[0] for x,y in zip(A,A[1:]))
    return A
f,u=read('F',202),read('U',180)
knots=sorted({p[0] for p in f+u})
def limits(A,a,b):
    i=bisect_right([v[0] for v in A],a)-1
    if i<0 or i==len(A)-1:return [(F(0),F(0))]*4
    x,*v=A[i]
    y,*w=A[i+1]
    assert x<=a<b<=y
    return [tuple(F(j*(y-t)+k*(t-x),D*(y-x)) for t in (a,b)) for j,k in zip(v,w)]
def expup(x):
    assert 0<=x<10
    # For k>=60 the next term is < half the current term.
    s=F(2)
    for k in range(60,0,-1):s=1+x*s/k
    return s
def sqrtup(x):
    y=x*10**24
    k=isqrt(y.numerator//y.denominator)
    assert k*k<=y<(k+1)**2
    return F(k+(k*k<y),10**12)
def norms(sigma):
    sums=[F(0)]*8
    for a,b in zip(knots,knots[1:]):
        t=F(b-a,D)*expup(F(2*sigma*b,D))
        L,H=limits(f,a,b),limits(u,a,b)
        R=[(x-p,y-q) for (x,y),(p,q) in zip(L,H)]
        for i,(x,y) in enumerate(L+R):
            sums[i]+=t*max(x*x,y*y)
    return [sum(map(sqrtup,S)) for S in (sums[:4],sums[4:])]
for sigma,P,Q in [(17,'384.94','305.65'),(0,'8.55','3.52')]:
    A,B=norms(sigma)
    print(sigma,len(knots)-1,float(A),float(B))
    assert A<F(P) and B<F(Q)
