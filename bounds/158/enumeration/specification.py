import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path
U=10**6
D=2
# Square levels and choice of the last row, all in millionths.
def read(name):return json.loads(Path(name).read_text())
levels=[('P',524981,399999,399999,0,0,0)]
st=[(k*286600+3476)//3477 for k in range(6370,6450)]
sa=[4*t-1700000+15 for t in st]
for j,(t,a) in enumerate(zip(st,sa,strict=True)):
    levels.append(('S'+str(j+1),t,a,a,F(a,2),0,0))
kt=[532490, 533740, 534990, 537470, 541220]
rows=read('rows.json')
for j,(t,(a,z,r,c)) in enumerate(zip(kt,rows,strict=True)):
    assert all(type(x)==int for x in [a,z,r]) and 0<z<a and 0<=r<=2*(200-2*a)
    assert (j<3)==(r>0)
    levels.append(('C'+str(j+1),t,5000*a,5000*a,5000*z,0,5000*r))
assert len(levels)==86
