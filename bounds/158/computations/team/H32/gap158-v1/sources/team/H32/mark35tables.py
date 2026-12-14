from fractions import Fraction as F
from pathlib import Path
from math import factorial as fact,comb
def leg(n,x):
    a,b=F(1),x
    for i in range(1,n+1):a,b=b,((2*i+1)*x*b-i*a)/(i+1)
    return a
def tables():
    raw=iter(Path('hat35gauss.dat').read_text().splitlines());D=10**18
    with open('mark35leg.dat','w') as f:
        for s in raw:
            n=int(s)
            for i in range(n):
                x,w=map(int,next(raw).split())
                if n==20:
                    print(*(round(leg(j,F(x,D))*D) for j in range(20)),file=f)
if __name__=='__main__':tables()
