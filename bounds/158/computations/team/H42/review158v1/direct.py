"""Exact signed law test, independent of H14 partial fractions.
Set S=1, a=m-l. Collect exp(-u) coefficients. The only possible
exponent labels are 0, s*a, t*a, a/2, l+a/2, l+s*a,l+t*a,s*b,t*b
plus s*l,t*l,s*m,t*m,l from the multiplier transform.
All exponent arguments are distinguished at tested values. Coefficients
are homogeneous polynomials of degree <=2 in l,a after normalizing S,
with lower degrees also present, hence interpolate both variables.
On multiplying by (s*t*(s-t))^3 they have degree <=12 in s.
"""
from fractions import Fraction as F
from collections import defaultdict
from math import factorial
def primitive(p,k,z):
    # integral p(w) e^(-kw)dw at z after removing the exponential
    return -sum(v*F(factorial(j),factorial(j-i))*z**(j-i)/k**(i+1) for j,v in enumerate(p) for i in range(j+1))
def run(s,a,l):
    t=1-s;b=a+2*l;m=a+l
    acc=defaultdict(F)
    def add(e,z):
        acc[e]+=z
    def line(e,r,lo,hi,p):
        add(e+r*lo,-primitive(p,r,lo))
        if hi is not None:add(e+r*hi,primitive(p,r,hi))
    def area(r,h,j,c,d,A,B=0,C=0):
        # (A+B*w+C*v) dw dv/2, "h=None" means w=v
        for w,sgn in ((h,1),(j,-1)):
            if w is None:
                if sgn>0:line(0,r+F(1,2),c,d,(A+2*B,B+C))
            else:line(w/2,r,c,d,(sgn*(A+B*(w+2)),sgn*C))
    for r in ((s-t)/2,(t-s)/2):
        area(r,None,a,0,a,l)
        area(r,a,b,0,a,l+3*a/16,F(-3,16))
        area(r,b,None,0,a,l/2)
        area(r,None,b,a,b,b/2,F(-1,4),F(-1,4))
        area(r,b,None,a,b,3*b/16,0,F(-3,16))
        line(r*a,F(1,2),a,b,(a*a/64,-a/32,F(1,64)))
        line(r*a,F(1,2),b,None,(l*l/16,))
        line(b/2,r,0,a,(-l*l/16,))
        line(b/2,r,a,b,(-b*b/64,b/32,F(-1,64)))
    terms=[(F(0),1/(s*t)),(s,t/(s*(s-t))),(t,-s/(t*(s-t)))]
    for i,ci in terms:
        for j,cj in terms:
            p=ci*cj; e=i*m+j*l
            add(e,-p)
            for k,sign in ((i+j,1),(i+j-1,-1)):
                v=-sign*p*s*t
                if not k:add(e,l*v)
                else:add(e-k*l,v/k);add(e,-v/k)
    assert len(acc)==14 and set(acc)=={0,s*a,t*a,a/2,l+a/2,l+s*a,l+t*a,s*b,t*b,s*l,t*l,s*m,t*m,l}
    assert all(not v for v in acc.values()),(s,l,a,acc)
    return len(acc)
out={}
for i in range(52,69):
 for a in (F(1),F(2),F(3)):
    for l in (F(11),F(13),F(17)):
        z=run(F(i,101),a,l);out[z]=out.get(z,0)+1
print('exact signed law cancellations',out)
