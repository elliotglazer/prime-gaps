# Frozen H31/gapgatecert31.py
"""Produce verifiable Gauss nodes, weights and Fourier step by exact rational checks."""
from decimal import Decimal as D,getcontext
from fractions import Fraction as Q
from math import cos,pi
getcontext().prec=90
n=24
def leg(x):
    a,b=1,x
    for j in range(2,n+1):a,b=b,((2*j-1)*x*b-(j-1)*a)/j
    return b,n*(a-x*b)/(1-x*x)
S=10**36
# det eval near rounding points. On [-1,1], |P'_24|<=300 and |P''_24|<=24^4 by Markov.
def dec(i):return str(i)+'e-36L'
nodes=[];weights=[];prev=-1
for j in range(n):
    x=D(-cos((j+.75)*pi/(n+.5)))
    for _ in range(12):
        p,d=leg(x);x-=p/d
    a=int(x*S)
    lo=Q(a-1,S);hi=Q(a+1,S)
    assert prev<lo<hi<1 and leg(lo)[0]*leg(hi)[0]<0
    prev=hi
    d=abs(leg(Q(a,S))[1]);err=Q(n**4,S)
    assert d>err
    w=2/((1-x*x)*leg(x)[1]**2)
    h=int(w*S)
    lower=2/((1-min(abs(lo),abs(hi))**2)*(d+err)**2)
    upper=2/((1-max(abs(lo),abs(hi))**2)*(d-err)**2)
    assert Q(h,S)-Q(1,10**25)<lower<upper<Q(h,S)+Q(1,10**25)
    nodes.append(dec(a));weights.append(dec(h))
print('const R nodes[]={'+','.join(nodes)+'};')
print('const R weights[]={'+','.join(weights)+'};')
