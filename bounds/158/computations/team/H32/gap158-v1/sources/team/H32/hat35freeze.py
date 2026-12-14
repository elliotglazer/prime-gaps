"""Write fixed rational sample in H32. Paths relative to H32."""
from cont35 import *
T=Trial(250)
scale=10**15
v=lambda x:round(float(x)*scale)
with open('hat35.dat','x') as f:
    print(scale,v(T.norm),v(T.til),file=f)
    for A in [T.F,T.U]:
        print(len(A.x),file=f)
        for x,vals in zip(A.x,A.y):print(v(x),*(v(y) for y in vals),file=f)
assert v(T.F.x[-1])==286600000000000 and v(T.U.x[-1])<=262860000000000
