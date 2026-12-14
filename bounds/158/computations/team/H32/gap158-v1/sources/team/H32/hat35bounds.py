"""Uniform inequalities for the hat35 unmarked integration. No float is used to decide bounds."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
q=lambda x:F(str(x))
def E(x,n=170):
    x=q(x);s=sum(x**j/factorial(j) for j in range(n+1))
    assert x<n/2
    return s,s+2*x**(n+1)/factorial(n+1)
def arctan(x):
    a=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(23))
    return a-x**47/47,a
l,h=arctan(F(1,5));r,s=arctan(F(1,239))
assert q('3.1415926535897932384')<16*l-4*s<16*h-4*r<q('3.1415926535897932385')
Y=F(2866,10000);A=Y/164
rho=F(1,1000)
assert 2*F(1,2)**26/factorial(26)<F(1,10**32)
assert 2*F(34,100)**61/(61*(1-F(34,100)**2))<F(1,10**28)
# Exact cuts, equality between F and U knots allowed.
lines=iter(Path('hat35.dat').read_text().splitlines())
D,c,b=map(int,next(lines).split())
assert D==10**15 and 0<c<24*D and 0<b<13*D
steps={Y*j/3477 for j in range(3478)}
for idx in range(2):
    x=None
    for j in range(int(next(lines))):
        raw=[F(int(v),D) for v in next(lines).split()]
        n,y=raw[0],raw[1:]
        assert max(map(abs,y))<20 and 0<n<=Y
        if x is not None:
            assert n-x>F(5,10**4)
            assert max(abs(t-u)/(n-x) for t,u in zip(y,f))<80000
        for t in (n,n-F(593,4000)):
            if t>0:steps.add(t)
        x,f=n,y
    assert n==Y if not idx else n<=Y*3189/3477
ordered=sorted(steps)
assert len(ordered)==3807
assert all(F(1,10**12)<t-s<F(83,10**6) for s,t in zip(ordered,ordered[1:]))
# Common diagonal alias/envelope and real-axis tail
mass=q(1.01)
perr=576*mass**34/(E(34)[0]-1)
ratio=F(1152,1)/(2*q(3.14)*800)
terr=2*mass**2*800*ratio**29/28*E(34*Y)[1]
print('Fourier',float(perr),float(terr))
assert perr+terr<q('3e-12')
# Gauss and primitive radii.
g=24*E(13*rho/2)[1]*A/(A-rho)
u=(q(.01)+rho)/(q(.01)-rho)
assert g<60 and (5*u**3+3*u)/2<7 and u>1
assert E(34*rho+2*q(3.142)*800*rho)[1]<200
M=60**2*7**2*2*200
def err(d,r,t):return t*r**d/(1-r)
assert 2*Y*err(32,F(1,8),M)<q('1e-18')
dprim=err(22,F(12501,100000),60*7*2)
assert dprim*q(.00026)<q('1e-18')
assert dprim*q(.00026)**2<q('1e-21')
# Outer continuation, on final pieces.
Z=E(34*(Y+rho)+2*q(3.142)*800*rho)[1]*1601*mass**35
assert Z<10**10
assert (Y+4*rho)*60*2*7*(20+80000*rho)<30000
Mout=Z*16*30000**2*35*600*2
gerr=2*Y*err(28,F(83,2000),Mout)
print('Gauss uniform outer',float(gerr))
assert gerr<q('1e-10')
# Bound the price integrals by exact arithmetic
p,q0=zip(*(map(int,row.split()) for row in Path('hat35prices.dat').read_text().splitlines()))
assert len(p)==len(q0)==3477
Psum=sum(F(10**15,v) if v else 0 for v in p)*Y/3477
Qsum=sum(q0)*Y/(3477*10**13)
assert Qsum<2 and Psum<2
assert 80**2*Y*mass<44**2
total=q('3e-12')*(80**2*Y+35*44**2*(2*Y+Psum+Qsum))+gerr
print('price mass',float(Psum),float(Qsum),'analytic loss',float(total))
assert total<q('1e-6')
