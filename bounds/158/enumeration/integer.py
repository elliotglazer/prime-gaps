"""Five whole-bin comparisons on the same positive kernel, with Python integers."""
from math import comb,factorial,prod,lcm
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
from pathlib import Path
import json,sys
from specification import rows,read
mix=read('mix.json')
def up(x,y):return -(-x//y)
def boxes(n,a):
    # The bit for sum s in rank k has index 20s+k (no carry since n<20).
    # Mask out subsets whose entire interval is in the forbidden cut.
    m=200-a;rho=m-a
    assert 2<=n<=19 and n*rho<200 and (a-1)//rho<=rho
    bad=sum(((1<<(min(n,m-v)+1))-1)<<(20*v) for v in range(a,m+1))
    def fill(q,last,r,left,bits):
        if r==0:
            assert 0<left<n
            x,y=sorted([a,m-left+1])
            if not ((bits>>(20*x))&((1<<(20*(y-x)))-1)):yield q,left
            return
        start=last if r>1 else max(last,left-(n-1))
        for v in range(start,(left-1)//r+1):
            new=bits<<(20*v+1)
            if not new&bad:yield from fill(q+(v,),v,r-1,left-v,bits|new)
    yield from fill((),rho,n,200,1)
# Positive mixture. All radii have denominator 10000.
assert all(type(x)==int and x>0 for k,x in mix)
assert all(type(j)==int for k,x in mix if type(k)==list for j in k)
coeff={k if type(k)==str else tuple(k):v for k,v in mix}
assert len(coeff)==len(mix) and min(coeff.values())>=0
assert {k for k in coeff if type(k)==str}=={'small','r2199','r2760'}
def radius(k):return min(999,2760-25*(len(k)+sum(k)))
def repeats(q):return prod(factorial(t) for t in Counter(q).values())
radii=(999,2199,2760)
mult=(coeff['small'],coeff['r2199'],coeff['r2760'])
l=lcm(*radii,*(radius(k) for k in coeff if type(k)==tuple))
mark={}
for key,x in coeff.items():
    if type(key)==tuple:
        r=radius(key)
        assert 1<=len(key)<=4 and min(key)>=20 and tuple(sorted(key))==key and r>0
        mark[key]=r,x*prod(key)*repeats(key)*(l//r)
W=l*sum(coeff.values())
D=125*10000*W
@lru_cache(maxsize=200000)
def free_bounds(q):
    # For every radius, enclose each subset term by its two endpoint values.
    lower=list(radii);upper=list(radii)
    for k in range(1,min(len(q),3)+1):
        for v in combinations(q,k):
            b=50*sum(v)
            if b>=2760:continue
            for j,r in enumerate(radii):
                if b>=r:continue
                if k&1:
                    lower[j]-=r-b
                    upper[j]-=max(0,r-b-50*k)
                else:
                    lower[j]+=max(0,r-b-50*k)
                    upper[j]+=r-b
    if q:lower[-1]+=50*max(0,200-sum(q)-sum(i>=55 for i in q))
    return sum(u*(l//r)*max(0,x,-y)**2 for r,u,x,y in zip(radii,mult,lower,upper))
def kernel(q):
    w=free_bounds(q)
    eligible=tuple(i for i in q if i>=20)
    for d in range(1,min(4,len(eligible))+1):
        for key in combinations(eligible,d):
            if key in mark:
                r,c=mark[key]
                t=r
                for i in q:
                    if 50*i>=r:break
                    t-=r-50*i
                if t>0:w+=c*t*t
    return 124*w+699*W

@lru_cache(None)
def vol(n,h):
    return sum((-1)**i*comb(n,i)*(h-i)**(n-1) for i in range(h))
def residual(q,a,z,r,c):
    n=len(q)
    def visit(i,w,pivot,d,tag):
        ans=c.get((d<<52)+tag,0)
        for j in range(i,n):
            v=q[j]
            p=v if v<z else pivot
            if w+v-p>=a:break
            ans+=visit(j+1,w+v,p,d+1,tag*128+v//4 if d<4 else 0)
        return ans
    tot=visit(0,0,0,0,0)
    if n==0:return tot-10**9
    # For each short singleton count all unordered partitions of the other factors.
    sizes=[0]
    for v in q:sizes+=[x+v for x in sizes]
    for i,v in enumerate(q):
        if v>=r:break
        rest=((1<<n)-1)^(1<<i);j=(rest-1)&rest
        while j:
            t=j^rest
            if j<t and sizes[j]<a and sizes[t]<a:tot+=c.get(-v,0)
            j=(j-1)&rest
    return tot
@lru_cache(None)
def desc(k,d,j):
    # Orders of k letters with d descents and first rank j, indexed from 1.
    if not 0<=d<k:return 0
    if k==1:return 1
    return sum(desc(k-1,d-(i<j),i) for i in range(1,k))
@lru_cache(None)
def cut(n,h):
    k=n-1
    assert vol(n,h)==sum(desc(k,h-1,j) for j in range(1,k+1))
    return sum((k-i)*desc(k-1,h-2,i) for i in range(1,k))
def cost(q,h,a,z,r,c):
    s=residual(q,a,z,r,c)**2
    if not q:return up(s*D*10**20,kernel(q))
    n=len(q);m=2*(q[0]+1)
    j=prod(i+1 for i in q)
    v=j*n*m
    b=h*(m-h)*sum(j//(i+1) for i in q)
    assert 0<=b<v
    E=vol(n,h)
    g=cut(n,h) if any(x+y==a-1 for x,y in combinations(q,2)) else 0
    u=q[0]
    assert 0<=g<=E and h<u
    num=200*(E*(v-b)*u-g*v*(u-h))*s*D*10**20
    assert num>=0
    den=factorial(n-1)*prod(q)*repeats(q)*v*kernel(q)*u
    return up(num,den)
def price(row):
    a,z,r,raw=row
    assert 200-2*a>=14 and 0<=r<=2*(200-2*a) and 0<z<a
    assert all(type(k)==type(v)==int for k,v in raw)
    c=dict(raw)
    assert len(raw)==len(c) and 0 in c
    ans=cost((),0,a,z,r,c);size=1
    for n in range(2,199//(200-2*a)+1):
        for q,h in boxes(n,a):
            ans+=cost(q,h,a,z,r,c)
            size+=1
    print('C',a,z,r,'boxes',size,'upper',up(ans,10**20),flush=True)
    return up(ans,10**20)
if __name__=='__main__':
    costs=[price(row) for row in rows]+[up(D*10**18,kernel(()))-10**18]
    print('terminal',costs[-1])
    assert min(costs)>0 and costs==sorted(costs)
    Path('cost.json').write_text(json.dumps(costs))
