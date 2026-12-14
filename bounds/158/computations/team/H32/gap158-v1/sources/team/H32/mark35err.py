"""Upward enclosure for downstream multiplies after H32 (1394)."""
from pathlib import Path
from decimal import Decimal as D,getcontext,ROUND_CEILING
import sys
getcontext().prec=44
getcontext().rounding=ROUND_CEILING
directory=Path(sys.argv[1] if len(sys.argv)>1 else Path('mark35scratch.txt').read_text().strip())
b=[[D(0)]*26 for i in range(5)]
for n in range(296):
    lines=(directory/f'p{n}.bnd').read_text().splitlines()
    assert len(lines)==5
    for u,l in zip(b,lines):
        v=list(map(D,l.split()))
        assert len(v)==26 and min(v)>=0
        for i,z in enumerate(v):u[i]+=D('2.00000000000001')*z+D('1e-100')
tri=[[None]*12 for i in range(12)]
for j,t in enumerate(Path("mark35tri.dat").read_text().splitlines()):
    tri[j//12][j%12]=[(abs(D(x))+1)/10**18 if int(x)!=0 else D(0) for x in t.split()]
    assert all(int(x)==0 or abs(int(x))>=10**9 for x in t.split())
def show(l,a):print(l,*(f'{x:.5E}' for x in a))
inflate=D('1.000000000001')
fft=D('5e-14')
def init(v):
    # atom plus 12 Legendre coefficients. Include roundoff in norms.
    a=[v[3]+v[5]]+v[6:18]
    # local interpolation residual 2e−13 including GL20 integration
    e=20*v[2]+v[5]+sum(v[18:])+fft*sum(a)+D('2e-13')
    return [x*inflate for x in a],e
def add(A,B):
    a,e=A;b,f=B
    u=[x+y for x,y in zip(a,b)]
    return [x*inflate for x in u],e+f+D('1e-15')*sum(u)
def prod(A,B,verbose=True):
    a,e=A;b,f=B
    u=[a[0]*b[0]]+[a[0]*b[j]+a[j]*b[0] for j in range(1,13)]
    loss=0
    for i in range(12):
        for j in range(12):
            for l,t in enumerate(tri[i][j]):
                w=2*a[i+1]*b[j+1]*t
                if i+j>14 or l>11:loss+=w
                else:u[l+1]+=w
    op=e*(sum(b)+f)+f*sum(a)
    rnd=D('1e-13')*sum(u)+D('1e-16')*sum(a)*sum(b)
    if verbose:show('product',(sum(u),op,loss,rnd))
    return [x*inflate for x in u],op+loss+rnd
L,H,D2,E,F=[init(v) for v in b]
H2=prod(H,H)
I=([D(1)]+[D(0)]*12,D(0))
c=D('.260129103995')
M=[(c,0,I),(35,1,L),(595,2,H2)]
N=[(2*c*v,m,p) for v,m,p in M]+[(c*c,0,I),(35,1,E),
   (1190,2,prod(L,L)),(2380,2,prod(F,H)),(595,2,prod(D2,D2)),
   (39270,3,prod(add(L,D2),H2)),(314160,4,prod(H2,H2))]
assert 35*34*33*32//4==314160
freq=[tuple(D(x)*D("1.000001") for x in l.split()[1:]) for l in Path(sys.argv[2] if len(sys.argv)>2 else "mark35freq.log").read_text().splitlines()]
def loss(items):
    s=x=y=0
    for v,m,(a,e) in items:
        w,t,_=freq[m]
        s+=v*sum(a)*(w+t)
        x+=v*e*w
        y+=v*sum(a)*t
    z=D('1e-13')*s
    r=(fft*445+D('2e-12'))*s
    show('subtotal norm local bg arithmetic inverse',(s,x,y,z,r))
    return x+y+z+r
em=loss(M);en=loss(N)

Fhat,Rhat=390,320
facM=2*Fhat*Rhat;facN=D(14)/13*Rhat**2+D(26)/25*Fhat**2
charge=em*facM+en*facN
show('charged bound M,N,total',(em,en,charge))
assert charge<D('.00013')
# Generous whole-variation estimates, including all atoms.
wl,wh=D('.30'),D('.25')
wd,we,wf=D('.125'),D('.175'),D('.15')
mm=[c,35*wl,595*wh*wh,0,0]
nn=[c*c,2*c*mm[1]+35*we,2*c*mm[2]+1190*(wl*wl+2*wf*wh+wd*wd/2),
    39270*(wl+wd)*wh*wh,314160*wh**4]
# alias and h>800 variation. h=192,...,800 by explicit table.
tm=sum(m*row[-1] for m,row in zip(mm,freq));tn=sum(n*row[-1] for n,row in zip(nn,freq))
large=facM*tm+facN*tn
alias=D('3e-12')*(sum(mm)*2*10*5+sum(nn)*(D(14)/13*5**2+D(26)/25*10**2))
show('tails', [large,alias,charge+large+alias])
assert large+alias<D('.00005')
assert charge+large+alias<D(".00013")
