"""H32 exact coefficients (1394), numerator over 10^18."""
from math import comb,factorial
from fractions import Fraction as F
def legco(n,i):
    return (-1)**(n-i)*comb(n,i)*comb(n+i,i)
def triangle(n,m):
    p=[0]*(n+m+2)
    for i in range(n+1):
        for j in range(m+1):
            p[i+j+1]+=F(legco(n,i)*legco(m,j)*factorial(i)*factorial(j),factorial(i+j+1))
    # integral u^i P_l(2u-1) du = i!² / ((i-l)!(i+l+1)!)
    return [(2*l+1)*sum((p[i]*F(factorial(i)**2,factorial(i-l)*factorial(i+l+1)) for i in range(l,len(p))),F()) for l in range(24)]
D=10**18
with open("mark35tri.dat","w") as f:
    z=0;mx=0
    for n in range(12):
        for m in range(12):
            t=triangle(n,m)
            for l,v in enumerate(t):
                assert v==0 or max(n,m,l)*2<=n+m+l+1
                assert abs(v)<=1
                assert v==0 or abs(v)*D>1
                mx=max(mx,abs(v));z+=v!=0
            print(*(round(i*D) for i in t),file=f)
print('triangles',z,'max',mx)
