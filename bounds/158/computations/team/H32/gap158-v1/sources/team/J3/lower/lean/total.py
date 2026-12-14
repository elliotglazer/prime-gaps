"""Exact leaf checks. Input ball inequalities are independent assumptions from the three C++ runs."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
p,q=zip(*(map(int,r.split()) for r in Path('hat35prices.dat').read_text().splitlines()))
Y=F(2866,10000);H=Y/3477;X=3189*H
assert len(p)==len(q)==3477
for n,v,k in [(35,F(3556,1000),18),(2,F(694,1000),6)]:
 assert sum(v**i/factorial(i) for i in range(k+1))>n
d1=35*F(3556,1000)*Y/34
dq=max(35*(Y-j*H)*v/10**13 for j,v in enumerate(q))
dp=max(F(694,1000)*(35*X-33*max(F('0.2133'),j*H))+35*(X-j*H)*(F(10**15,v)-1) for j,v in enumerate(p[:3189]))
print('D1 Dq Dp',float(d1),float(dq),float(dp))
assert d1<F('1.05') and dq<F('1.216') and dp<F('1.50')
m,n,j,sf,su=map(F,('10.77','10.891','7.704','21.5','.432'))
assert F('5.58534')+F('5.15481')+F('.028')<m
assert F('10.862')+F('.028')<n
assert F('2.52017')+F('5.15481')+F('.028')<j
assert F('21.381')+F('.1')<sf and F('.4061')+F('.025')<su
def root(t):
 from math import isqrt
 return F(1+isqrt(10**6*t.numerator//t.denominator),10**3)
c1,c2=root(4*35*Y*m*sf),root(4*35*X*n*su)
v=c1+c2+F('1.216')*m+F('1.50')*n+F('2.05')*j+13*m+25*j
print('adjoints ppm',c1,c2,'gates ppm',float(v),'C sufficient',float(v+8867))
assert v<490
