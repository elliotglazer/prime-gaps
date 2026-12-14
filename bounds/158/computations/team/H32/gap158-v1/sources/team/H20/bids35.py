"""Retarget 3477 legal H17/fresh annuli to H32/cont35-250 shell densities."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil
import json,runpy,sys
import numpy as np
cp=runpy.run_path('split-check.py')
R=10**15;T=10**13
P0,Q0=cp['check'](Path('split-freshaterm.json'),True,1)
Y=F(286600,10**6);H=Y/3477
last,free,cuts,A0,J0=cp['rows'](True)
X=last*H
A=np.array(list(map(float,A0)));J=np.array(list(map(float,J0)))
def load35(n):
 ar=np.load('../H32/cont35-%d-shells.npz'%n)
 return [ar[k] for k in ['F','U','H']]
ff,uu,hh=load35(250)
for r0 in (ff,uu):assert len(r0)==3477 and min(r0)>-1e-12
def price(f,u,h,P,Q,lim=3182):
 return 2*h.sum()-f@(np.asarray(Q)/T)-u[:lim]@(R/np.asarray(P[:lim]))
def schur(P,Q,lim=3182,prt=True):
 X=lim*H
 d1=35*F(3556,1000)*Y/34
 dq=max(35*(Y-j*H)*q/T for j,q in enumerate(Q))
 dp,j=max((F(694,1000)*(35*X-33*max(F(2133,10000),i*H))+35*(X-i*H)*(F(R,p)-1),i) for i,p in enumerate(P[:lim]))
 if prt:print('D1,Q,P,loc',round(float(d1),6),round(float(dq),7),round(float(dp),8),j,flush=True)
 return d1,dq,dp
def totals(P,Q):
 vals=[]
 for n in (190,250):
    f,u,h=load35(n)
    now=price(f,u,h,P,Q);past=price(f,u,h,P0,Q0)
    vals.append((n,round(now,11),round(1e6*(now-past),6)))
 print('values ppm',vals,flush=True)
def rc(x):return np.cumsum(x[:,::-1],axis=1)[:,::-1]
def pava(u,g):
 st=[]
 for a,b in zip(np.diff(np.r_[0.,u]),g):
    st.append((a,b,1))
    while len(st)>1 and st[-1][0]*st[-2][1]<=st[-2][0]*st[-1][1]:
        p,q,s=st.pop();r,t,w=st.pop();st.append((p+r,q+t,s+w))
 return np.repeat([np.sqrt(max(z,1e-38)/max(y,1e-38)) for z,y,_ in st],[t for _,_,t in st]).clip(1e-8,1e4)
def solve(f,u,mode=1,nt=260,verbose=True):
 c=list(map(float,cp['fees'](mode)))
 k=len(A);d=np.r_[np.full(k,c[0]),c]
 jj=np.arange(free,3477);nn=len(jj)
 cut=np.clip(np.array(cuts)[None,:]-(jj[:,None]+1),0,last)
 w=np.diff(np.r_[0.,np.cumsum(u[:last][::-1])][last-cut],axis=1)*-1
 w=w.clip(0)
 pi=np.full((nn,k+1),1/(k+1))
 def est():
    L=rc(pi[:,:k]/J)
    inv=1/np.cumsum(A/L,axis=1)
    rt=pi[:,-1,None]/d
    rt[:,:k]+=inv
    cw=1/rt
    g=w*cw**2
    s=rc(g[:,:k]*inv**2)*A/L**2
    rates=np.c_[np.cumsum(s,axis=1)/J,(g/d).sum(axis=1)]
    return rates,(w*cw).sum(axis=1)
 for a in range(nt):
    rate,z=est()
    pi*=np.sqrt(rate)
    np.maximum(pi,1.e-22,out=pi)
    pi/=pi.sum(axis=1)[:,None]
 rate,z=est()
 q=pava(z,f[jj])
 # Homogeneity and supporting plane lower for the cost on each prefix
 lo=2*z-rate.max(axis=1)
 if verbose:print('e',z[-1],lo[-1],'q',q[:5],q[-1],flush=True)
 return q,pi,z,lo
def plan(q,pi,budget,path):
 b=F(str(budget))
 vq=[min(int(t*T),int(T*b/(36*(Y-j*H)))) for j,t in enumerate(q,free)]
 assert min(vq)>0 and vq==sorted(vq)
 plan=[]
 for j,v in enumerate(vq):
    if j+1==len(vq) or v<vq[j+1]:plan.append([j+1+free,v,[max(1,round(t*10**16)) for t in pi[j]]])
 path.write_text(json.dumps(plan,separators=(',',':'))+'\n')
if __name__=='__main__':
 print("base",float(H*3182),float(H*3181),np.where(uu>1e-25)[0][-1],uu[3175:3189]);assert float(H*3182)>.26223115;totals(P0,Q0);schur(P0,Q0)
 q,pi,cost,lo=solve(ff,uu)
 print('active costs',sum(ff[free:]*q),sum(np.diff(np.r_[0,cost])/q))
 for b in [.8,1.,1.2,1.5,1.8]:
    print('budget',b)
    path=Path('bids35-%02d.json'%int(b*10))
    plan(q,pi,b,path)
    P,Q=cp['check'](path,True,1)
    s=schur(P,Q)
    totals(P,Q)
    if b==1.8:np.savez('bids35.npz',psafe=np.array(P)/R,qsafe=np.array(Q)/T)
