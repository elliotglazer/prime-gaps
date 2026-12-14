"""Rational replay with integer ceilings. H20. Run in team/H20."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil
from itertools import accumulate
from hashlib import sha256
import sys,json
rho0=10**13;R=10**15;E=10**34
f1=Path('../../gap162/source/v1')
def read(p):return json.loads(p.read_text())
def fees(mode):
 mix=read(f1/'mix.json')
 tw=sum(t for k,t in mix)
 assert [k for k,v in mix[:3]]==['small','r2199','r2760'] and all(type(k)==list for k,t in mix[3:])
 w=[(F(124*t,125*tw),F(s,10000)) for (_,t),s in zip(mix[:3],[999,2199,2760])]+[(F(1,125),F(699,10000))]
 K=sum(wi*s for wi,s in w)
 assert ceil(10**18/K)==3727180159415918365
 vals=[F(1,K)-1,F(1,K)-sum(wi*s*s for wi,s in w)/K**2,(1-F(276,1000))/K]
 d=[550808538222859167,625344697068963665,803723422765155538,1065134067272878168,1335845685298959493,ceil(10**18*vals[mode])]
 return [F(t,10**18) for t in d]
def rows(fresh):
 if fresh:
    row=read(Path('../H17/freshrows.json'))
    starts=[t for t,*_ in row]+[10**6]
    a=[a for t,a,*_ in row[1:-5]]
    assert len(a)==87 and a[-1]==428430 and starts[-6:]==[533297,534558,535746,538117,541220,1000000]
    last=3189;free=3190
 else:
    starts=[524981]+[ceil(F(286600*k,3477)) for k in range(6370,6450)]+[532490,533740,534990,537470,541220,1000000]
    a=[4*t-1700000+15 for t in starts[1:-6]];last=3184;free=3185
 cuts=[v*3477//286600 for v in starts]
 assert cuts[0]==last+free and cuts==sorted(set(cuts)) and all(x<y for x,y in zip(a,a[1:]))
 A=[];J=[];dr=0
 for t in a:
    d=t-400000
    recip=0
    for z,c in enumerate((2,4,6,3),1):
       delta=F(5*d,10**6*c)
       u=(1-(5-z)*delta)/5
       recip+=1/(u**z*(u+delta)**(5-z))
    b=3300 if fresh else 3200
    assert recip<4*b and d>dr
    A.append(F(b*625*(d**4-dr**4),720*10**24))
    v=F(1230*10**6-1100*min(d,26400),10**6)*F(d**2,10**12)
    if d>26400:
       assert t+2*61700<552000
       v*=F(628,617)*F(147200,200000-2*d)**2
    J.append(v);dr=d
 return last,free,cuts,A,J
def check(path,fresh,mode):
 plan=read(path)
 last,free,cuts,A,J=rows(fresh)
 d=fees(mode)
 inc=[0]*(last+1);Q=[0]*free
 for (j,q,W),following in zip(plan,plan[1:]+[None]):
    assert len(W)==len(A)+1 and min(W)>=0 and min(W[-2:])>0 and all(type(x)==int for x in [j,q,*W])
    assert q>0 and len(Q)<j<=3477
    assert q*36*286600*(3477-len(Q))*10<=18*10**6*3477*rho0
    Q.extend([q]*(j-len(Q)))
    rho=F(rho0,q)-(F(rho0,following[1]) if following else 0)
    assert rho>0
    wt=sum(W);L=[];cost=0
    for w,ju in zip(reversed(W[:-1]),reversed(J)):
       cost+=E*w*ju.denominator//(wt*ju.numerator)
       L.append(cost)
    assert min(L)>0
    nested=0;v=[]
    for a,lr in zip(A,reversed(L)):
       nested+=ceil(E*E*a/lr)
       rate=E*E//nested+E*W[-1]*d[0].denominator//(wt*d[0].numerator)
       v.append(ceil(F(E*E,rate)))
    v.extend(ceil(E*t*wt/W[-1]) for t in d)
    l=[max(0,min(last,t-j)) for t in cuts]
    for st,end,cost in zip(l[:-1],l[1:],v,strict=True):
       add=ceil(rho*cost)
       inc[st]+=add;inc[end]-=add
 D=list(accumulate(inc))
 assert min(D)>=0 and D[-1]==0 and len(Q)==3477
 P=[R*E//(E+u) for u in D[:-1]]+[0]*(3477-last)
 assert all(x*y==0 for x,y in zip(P,Q))
 return P,Q
if __name__=='__main__':
 import numpy as np
 for key in sys.argv[1:]:
    token='split-'+key
    P,Q=check(Path(token+'.json'),key.startswith('fresh'),2 if key.endswith('x') else int('both' in key or 'term' in key))
    f=np.load(token+'.npz')
    dp=np.max(abs(np.asarray(P)/R-f['p']));dq=np.max(abs(np.asarray(Q)/rho0-f['q']))
    print(token,'end',P[max(i for i,t in enumerate(P) if t)],'max diff',dp,dq,'hash',sha256(str((P,Q)).encode()).hexdigest()[:20])
    assert dp<1e-8 and dq<1e-9
