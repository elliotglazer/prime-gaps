"""Rational small-v upper for H14 virtual adjoints. No floating integration."""
from fractions import Fraction as Q
from pathlib import Path
from math import factorial
D,C,B=map(int,Path('../H32/hat35.dat').read_text().splitlines()[0].split())
Y=Q(2866,10000)
a=Y/164
def E(z,n):return sum(z**i/factorial(i) for i in range(n+1))
def g2(x):
    y=x/Y
    return ((Q(982,1)/(1+164*y)+Q(18,1)/(1+y/10))*C/(D*1000))**2/E(x*B/D,2)
def up(t):
    z=10**16
    return Q(-(-t*z//1),z)
# Left endpoint majorants. The derivative of each positive factor is nonpositive.
m0=Q(0)
for i in range(9):
    lo=Q(0) if i==0 else a*2**(i-1)
    hi=min(Y,a*2**i)
    m0+=sum(up(g2(lo+(hi-lo)*j/512)*(hi-lo)/512) for j in range(512))
assert m0<Q(11,10)
def M(l):
    # Excess over 1/14 supported on 14x/l <=3. Upper e^(-t) by reciprocal Taylor.
    n=800;step=3*l/(14*n)
    assert E(Q(3),5)>14
    return up(m0/14+sum(up(step*g2(j*step)*max(0,1/E(Q(3*j,n),10)-Q(1,14))) for j in range(n)))
b=Q(41,40);last=Q(7,1000)
assert b**331>=3500
# Read bins descending. Top of bin r is last/b^r.
sg=0
for first,stop in [(0,7),(7,15),(15,25),(25,331)]:
    lim=last/b**first
    m=M(up(lim))
    print(first,stop,float(lim),float(m))
    sg+=m**33*(stop-first)
u=Q(3,2)*14*b
ex=E(u,80)+u**81/factorial(81)/(1-u/82)
assert E(Q(357,100),21)>35
for bound,limit in [(Q(42,10),Q(1,10)),(Q(21,10),Q(1,40))]:
    ppm=10**6*35*Q(105,1000)*bound**2*35*ex*sg*m0
    print('ppm',float(ppm))
    assert ppm<limit
