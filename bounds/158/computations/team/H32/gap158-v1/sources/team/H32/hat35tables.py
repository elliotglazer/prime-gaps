"""Exact quadrature table certification. Generates data for hat35 interval checks."""
import runpy
from fractions import Fraction as F
from pathlib import Path
from scipy.special import roots_legendre
def rat(n,x):
    a,b=F(1),x
    for k in range(2,n+1):
        a,b=b,((2*k-1)*x*b-(k-1)*a)/k
    return a,b
# Enclose each algebraic Gauss point by a rational interval of width 2^-104.
def build(n):
    x,_=roots_legendre(n)
    last=F(-1)
    for y in x:
        p=F.from_float(float(y));l=p-F(1,10**10);r=p+F(1,10**10)
        def sign(t):return rat(n,t)[1]>0
        assert last<l and r<1 and sign(l)!=sign(r)
        sl=sign(l)
        for _ in range(76):
            m=(l+r)/2
            if sign(m)==sl:l=m
            else:r=m
        last=r
        assert rat(n,l)[1]*rat(n,r)[1]<0
        # |P_{n-1}'|≤n² by Markov. Weight=2(1-x²)/(n P_{n-1}(x))².
        y=(l+r)/2;den=abs(rat(n,y)[0])
        w=2*(1-y*y)/(n*den)**2
        err=n*n*(r-l)
        assert den>err
        R=F(10**18)
        x0=round(y*R);w0=round(w*R)
        assert max(abs(l*R-x0),abs(r*R-x0))<1
        assert (w0-1)<2*R*(1-y*y-2*(r-l))/(n*(den+err))**2<2*R*(1-y*y+2*(r-l))/(n*(den-err))**2<w0+1
        yield x0,w0
def makefile():
    p,q=runpy.run_path('../H20/split-check.py')['check'](Path('../H20/split-b35term.json'),True,1)
    assert len(p)==len(q)==3477 and min(p[:3189])>0 and max(p[3189:])==0
    with open('hat35prices.dat','w') as f:
        for a,b in zip(p,q):print(a,b,file=f)
    with open('hat35gauss.dat','w') as f:
        for k in [12,14,16,20,24]:
            print(k,file=f)
            for a,b in build(k):print(a,b,file=f)
    print('exact Gauss guards passed for 12,14,16,20,24 and price replay',min(p[:3189]),max(q))
if __name__=='__main__':makefile()
