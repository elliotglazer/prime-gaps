"""Independent symbolic identity for the signed two-probe law.
All variables formal. S=s+t=1 by simultaneous scaling of Fourier labels and tops.
Compare Laplace transforms in the positive root variables, with the two
signed lines retained and no restriction to the numerical top values.
"""
import sympy as h
from collections import defaultdict
s,x,y,a,l=h.symbols('s w v a l')
t=1-s
b=a+2*l # l=smaller top, a=difference
m=a+l
acc=defaultdict(list)
def add(loc,p):
    acc[h.expand(loc)].append(p)
def intp(p,z,k,lo,hi):
    # Exact primitives with coefficient p and exponential exp(-k z).
    u=h.expand(p)
    if not k:
        assert hi is not None
        q=h.integrate(u,z)
    else:
        q=h.S(0)
        while u!=0:
            q-=u/k
            u=h.diff(u,z)/k
    if hi is not None:yield k*hi,q.subs(z,hi)
    yield k*lo,-q.subs(z,lo)
def area(p,h0,h1,v0,v1,r):
    for e,q in intp(h.sympify(p)/2,x,h.Rational(1,2),h0,h1):
        for e1,q1 in intp(q,y,h.diff(e,y)+r,v0,v1):
            add(e.subs(y,0)+e1,q1)
for r in ((s-t)/2,(t-s)/2):
    area(l,y,a,0,a,r)
    area(l-3*(x-a)/16,a,b,0,a,r)
    area(l/2,b,None,0,a,r)
    area((2*b-x-y)/4,y,b,a,b,r)
    area(3*(b-y)/16,b,None,a,b,r)
    for p,lo,hi in [((x-a)**2,a,b),(4*l*l,b,None)]:
        for e,q in intp(p/64,x,h.Rational(1,2),lo,hi):
            add(e+r*a,q)
    for p,lo,hi in [(4*l*l,0,a),((b-y)**2,a,b)]:
        for e,q in intp(-p/64,y,r,lo,hi):
            add(e+b/2,q)
for i,ci in [(0,1/(s*t)),(s,t/(s*(s-t))),(t,-s/(t*(s-t)))]:
    for j,cj in [(0,1/(s*t)),(s,t/(s*(s-t))),(t,-s/(t*(s-t)))]:
        p=ci*cj; e=i*m+j*l
        add(e,-p)
        for k,sign in ((i+j,1),(i+j-1,-1)):
            k=h.expand(k);v=-sign*p*s*t
            if not k:add(e,l*v)
            else:add(e-k*l,v/k);add(e,-v/k)
for e,p in acc.items():
    z=h.cancel(sum(p))
    assert z==0,(e,z)
print('Two-probe exact transform cancellations',len(acc),'exponential coefficients, including both delta lines')
