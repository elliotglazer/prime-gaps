"""A two-difference schedule and bid replay with only physical entries."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import sys, json, runpy, os
here=Path(__file__).resolve().parent
team=here.parents[1]
sys.path.insert(0,str(team/'H17'))
import tripleguard as tr
PP=525858
Y=286600
W=3477
C=[532888,534040,535192,537470,541220]
prices=[430000,435000,440000,450000,465000]
def B(t):
 r=tr.opt(t,2)
 assert r is not None,t
 return 4*t-1700000-r
def schedule(tops=C,more=False):
 rows=json.load(open(team/'H17'/'freshrows.json'))
 tags=Counter(); worst={}
 def margin(name,v):
  if v<=0:raise ValueError((name,v,t))
  worst[name]=min(worst.get(name,(10**8,t)),(v,t))
 use=[]
 for row in rows:
  t,a,z,r,m= row[:5]; cc=0
  if t>=533297:
   cc=1+prices.index(a);t=tops[cc-1]
  elif t!=PP:
   a=B(t)
   if 7*a>=3000000:continue
   z=a;m=3*a-1000000
  if cc<4:
   gain=tr.opt(t,2)
   assert gain is not None,t
   assert a>=B(t)
   g=tr.guards(t,gain,2)
   margin('PD',min(g.values()))
   h=2*t-1000000;a0=B(t);e=5*gain+68
   j=t-a0-(e+5)//5;J=t-a0+4
   l,m2=[99988-((5*2**i-3)*e+4)//5 for i in range(2)]
   A=179800
   E=2*h-1;umin=min(83299,max(F(A,3),A-E))
   if cc==0:
    margin('red',min(l-umin-3,j-l-3))
    margin('blue',min(m2-h-9,j-umin+h-m2-4))
    tags['mixed']+=1
   else:
    margin('dense',min(E-(179800-48686),E-F(2*179800,3)))
    margin('fill1',min(l-h-9,h+j-l-4))
    margin('fill2',min(m2-(J+h+11-l),2*j+h-l-m2-4))
    tags['late']+=1
  else:
   assert 5*(4*(t+2)-1700000-a)+28<0
  if z:
   n=1000000-a-F(z,2)
   margin('L',5000000+4*n-12*(t+2)-72)
   # H17 maxgate L from its arithmetic tests
   D=n-(2*t+4-1000000)-17
   D=max(D,10**6-t-2-18-179800)
   margin('L-3/4',D-F(3*379800,4))
   margin('L-pair',D+2*F(525858-379800,3)-379800)
  if m is not None:
   dd=2*t-1000000+10
   if 2*dd+3*(t+2)+m<2000000 and 3*dd+t+2+m<1000000:
    tags['direct']+=1
   else:
    S=max(0,min(dd,F(m-dd,3)))
    margin('trace',10**6-dd-F(3*(t+2)+m,2)+F(S,8))
    margin('one',2000000-3*dd-2*(t+2)-m)
    tags['trace']+=1
  use.append([t,a,z,r,m])
 print('rows',len(use),use[-6:],tags,worst)
 return use
def setup(use,fit):
 os.chdir(team/'H20')
 base=runpy.run_path('split-check.py')
 src=Path('split-check.py').read_text().split("if __name__=='__main__':")[0]
 a=src.index("    row=read(Path('../H17/freshrows.json'))")
 b=src.index('    last=3189;free=3190')
 ns={'use':use};exec(src[:a]+"""    starts=[row[0] for row in use]+[10**6]
    a=[row[1] for row in use[1:-5]]
"""+src[b:],ns)
 pg={'cp':ns,'__name__':'lean'}
 fitcode=Path('bids35.py').read_text().split("if __name__=='__main__':")[0]
 exec(fitcode.replace("cp=runpy.run_path('split-check.py')","").replace("P0,Q0=cp['check'](Path('split-freshaterm.json'),True,1)",""),pg)
 cnt=pg['load35']; price=pg['price']
 if fit:
  import numpy as np
  u=pg['uu'].copy();u[:3189]=np.maximum(u[:3189],3e-8)
  q,pi,_,_=pg['solve'](pg['ff'],u,nt=250,verbose=False)
  pg['plan'](q,pi,1.25,here/'bare35seed.json')
 P,Q=ns['check'](here/'bare35seed.json',True,1)
 P0,Q0=base['check'](Path('split-b35term.json'),True,1)
 for n in [190,250]:
  data=cnt(n)
  print(n,'fee',price(*data,P,Q,3189),'change',1e6*(price(*data,P,Q,3189)-price(*data,P0,Q0,3189)))
 print('guards',list(map(float,pg['schur'](P,Q,3189,False))))
 return P,Q
if __name__=='__main__':
 use=schedule()
 if 'guards' not in sys.argv:setup(use,'fit' in sys.argv)
