"""Independent check of all level parameters, gains and prices. Units 1e-6.
Fresh T by shell endpoints. Read only selected improvements A, original level rows, normalized shares and frozen prices.
"""
from pathlib import Path
from fractions import Fraction as F
from math import ceil
import json,sys
src=Path('../../H32/gap158-v1/sources')
team=src/'team'
sys.path.insert(0,str(team/'H17'))
from tripleguard import opt
M=10**6
u=lambda f:json.loads(f.read_text())
Y=286600; h=F(Y,3477)
X=3189*h; P=525858
assert 262800<X<262920 and P//h==6379 and (3190*h)>236980
assert P-Y-h>236980 and 541220-Y-h>236980
assert P*2-379800>660000 and 525858-379800>2*541222-M+10
aC=(430000,435000,440000,450000,465000)
zC=(220000,210000,200000,185000,160000)
rC=(270000,260000,240000,0,0)
levels=[P]+[ceil(h*i) for i in range(6380,6461)]+[532888,534040,535192,537470,541220]
fresh=u(team/'H17/freshrows.json')
assert all(fresh[i][0]==levels[i] for i in range(82))
assert fresh[82][0]==ceil(h*6461)
assert tuple(row[1] for row in fresh[-5:])==aC
assert tuple(row[2] for row in fresh[-5:])==tuple(2*z for z in zC)
assert tuple(row[3] for row in fresh[-5:])==rC
def test(n,z):
    assert z>0,(n,z,T)
    margin[n]=min(margin.get(n,M),z)
margin={}; A=[];J=[]; old=0;nnew=0
for i,T in enumerate(levels):
    t=T+2
    if i<85:
        gain=opt(T,2); a0=4*T-1700000-gain
    if i<82:
        a=a0;z=F(a,2) if i else None
        assert (a==399999 if not i else (400000<a and 7*a<3*M))
        mu=F(3*a-M,2)
    else:
        a=aC[i-82];z=zC[i-82];r=rC[i-82]
        mu=min(F(3*a-M,2),r+2*a-M) if r else None
        assert (mu*2 if r else None)==fresh[i-87][4]
        if i<85:assert a>=a0
    if 1<=i<82:
        x=a-400000;assert x>old
        g=[F(5*x,c) for c in (2,4,6,3)]
        r=[F(M-(4-k)*v,5) for k,v in enumerate(g)]
        assert sum(M**5/r[k]**(k+1)/(r[k]+g[k])**(4-k) for k in range(4))<13200
        A.append(F(24*625*(x**4-old**4),5*24*2*4*6*3*M**4))
        j=(1230-F(1100*min(x,26400),M))*F(x*x,M*M)
        if x>26400:
            assert a+123400<552000
            j*=F(628,617)*F(147200,200000-2*x)**2
        J.append(j);old=x
    test('b-D',a+2*M-4*t-17-296500)
    test('b-ordinary',4*T-2*M-1-2*(347500-(a+2*M-4*t-17)))
    if i>=85:
        test('v08',-5*(4*t-1700000-a)-28)
    else:
        H=2*T-M; E=5*gain+68
        y=a0-400000;Z=t-525000
        inc=ceil(F(E+1,5));xi=ceil(F(2*(E+1),5));G=ceil(F(2*(E+1),3))
        q=400000+8*(Z-2)-2*(y+inc)-xi-G
        b,c=[99988-ceil((k-F(3,5))*E) for k in (1,2)]
        U=100000-F(8,5)-F(G,10)
        test('short',U-4*E)
        test('Z',q-(200000+8*Z+12))
        test('comp',q-b-c-8*E)
        test('last',b+c-4-8*Z-2*y-12-8*E)
        # [U]-L_i-2^(i-1)E*, use [U]>=100000+.6E*-1-.1G
        for v,k in ((b,1),(c,2)):test('diagonal',99999-v-(k-F(3,5))*E)
        lo=T-a0-inc;hi=T-a0+4
        if i<82:
            w=min(83299,max(F(179800,3),179800-2*H+1))
            test('two periods', min(lo-3-b,b-w-3,c-H-9,lo-w+H-4-c))
        else:
            test('late', min(2*H-1-(179800-48686),b-H-9,H+lo-4-b,c-(hi+H+11-b),2*lo+H-b-4-c))
    if z:
        I=M-a-z
        test('L',5*M+4*I-12*t-72)
        test('ordinary L',1304965+I-3*t)
        cap=max(I-(2*t-M)-17,M-t-18-179800)
        test('exceptional L', min(cap+97372-379800,cap-284850))
    if mu!=None:
        d=2*T-M+10
        test('T1',d-2-(2*t-M))
        if d+F(3*t,2)+mu>=M or 3*d+t+2*mu>=M:
            nnew+=1; sv=max(0,min(d,F(2*mu-d,3)))
            test('J112a',M-d-F(3*t,2)-mu+F(sv,8))
            test('J112b',F(M-t-mu,2)-F(3*d,4))
assert nnew==8 and len(A)==81
print('row margins',margin)
mix=u(src/'gap162/source/v1/mix.json')
w=sum(x[1] for x in mix)
r=[(F(1,125),F(699,10000))]+[(F(124*d,125*w),F(m,10000))for (_,d),m in zip(mix,(999,2199,2760))]
K=sum(a*b for a,b in r)
end=1/K-sum(a*b*b for a,b in r)/K**2
assert end<F('2.700172048053611395')
fees=[F(x,10**18) for x in [550808538222859167,625344697068963665,803723422765155538,1065134067272878168,1335845685298959493]]+[end]
plan=u(team/'J3/lower/bare35seed.json')
prices=[list(map(int,l.split())) for l in (team/'J3/lower/lean/hat35prices.dat').read_text().splitlines()]
assert len(prices)==3477
D=[0]*3190; qprev=0;ep=3190
# Bound the true prefix contribution separately at precision 10^-48.
B=10**48
for j0,(j,q,weights) in enumerate(plan):
    assert q>qprev and j>ep and min(weights)>=0
    assert all(prices[i-1]==[0,q] for i in range(ep+1,j+1))
    ep=j;qprev=q
    rho=F(10**13,q)-(F(10**13,plan[j0+1][1]) if j0+1<len(plan) else 0)
    assert rho>0
    wts=[F(k,sum(weights)) for k in weights]
    k=wts[-1];assert k>0
    # accumulate annulus costs on true rational inputs using upward monetary rounding
    v=0;ann=[]
    for w,g in zip(wts[-2::-1],J[::-1]):
        v+=w/g;assert v>0;ann.append(v)
    c=0;feesall=[]
    for m,g in zip(A,ann[::-1]):
        c+=ceil(B*m/g)
        feesall.append(1/(F(B,c)+k/fees[0]))
    feesall+= [b/k for b in fees]
    idx=lambda T:max(0,min(3189,T//h-j))
    i=idx(P)
    for f,t in zip(feesall,levels[1:]+[M],strict=True):
        u1=idx(t)
        if u1>i:
            cost=ceil(B*rho*f)
            D[i]+=cost;D[u1]-=cost
        i=u1
    assert i==3189
assert ep==3477
total=0
for i,u1 in enumerate(D[:-1]):
    total+=u1
    p,q=prices[i]
    assert 0<p<=10**15 and q==0
    assert (B+total)*p<=10**15*B,(i,total,p)
print('all 3477 prefix prices dominate exact envelope, terminal',float(end))
