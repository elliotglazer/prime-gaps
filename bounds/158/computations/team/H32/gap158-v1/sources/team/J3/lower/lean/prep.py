from pathlib import Path
import os,sys
here=Path(__file__).resolve().parent
team=here.parents[2]
sys.path[:0]=map(str,[here.parent,team/'H32'])
from bare35 import setup,schedule
from hat35tables import build
p,q=setup(schedule(),False)
os.chdir(here)
assert len(p)==len(q)==3477 and all(n>0 for n in p[:3189]) and max(p[3189:])==0
assert not any(x*y for x,y in zip(p,q))
assert min(p[:3189])>10**15//50 and max(q)<500*10**13
print('extremes',min(p[:3189]),max(q))
with open('hat35prices.dat','w') as f:
 for x,y in zip(p,q):
  assert 0<=x<=10**15 and 0<=y<10**18
  print(x,y,file=f)
with open('hat35gauss.dat','w') as f:
 for k in [12,14,16,20,24]:
  print(k,file=f)
  for x,y in build(k):print(x,y,file=f)
print('Gauss guards passed')
