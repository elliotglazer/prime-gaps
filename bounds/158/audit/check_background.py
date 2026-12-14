"""Rebuild the background powers in integer boxes and check actual double centres."""
from check_grid import grid, I
from fractions import Fraction as F
from pathlib import Path
from check_marked import paper, printed
import sys


def box(mid,radius):
    v,e=grid(mid),grid(radius)
    assert e>0
    return I(v.lo-e.hi,v.hi+e.hi)


def product(z,w):
    x,y=z
    a,b=w
    return x*a-y*b,x*b+y*a


def power(z,n):
    # Balance the factors to avoid repeatedly wrapping a rotated rectangle.
    assert n >= 1
    if n == 1:
        return z
    a=power(z,n//2)
    return product(a,a if n%2==0 else power(z,n//2+1))


def scaled(z,s):
    return z[0]*s,z[1]*s


def plus(z,w):
    return z[0]+w[0],z[1]+w[1]


def magnitude(z):
    return (abs(z[0])+abs(z[1])).upper()


def check(file,hexfile):
    raw=file.read_text().splitlines()
    assert len(raw)==801*16
    _,_,caps=printed(paper.read_text(encoding='utf8'))
    totals=[[F(0),F(0)] for _ in range(5)]
    errors=[F(0)]*5
    centres=hexfile.read_text().splitlines()
    assert len(centres)==192*5*16
    for h in range(801):
        A=[]
        for line in raw[16*h:16*(h+1)]:
            x,r,y,s=line.split()
            A.append((box(x,r),box(y,s)))
        for m in range(5):
            k=35-m
            w=scaled(power(A[0],k-2),grid(1 if h==0 else 2)/k)
            peak=err=F(0)
            for i in range(4):
                for j in range(4):
                    z=product(w,plus(product(A[4*i+j],A[0]),
                                     scaled(product(A[4*i],A[j]),k-1)))
                    peak=max(peak,magnitude(z))
                    if h>=192:
                        continue
                    *idx,x,y=centres[(h*5+m)*16+4*i+j].split()
                    assert list(map(int,idx))==[m,h,i,j]
                    factor=(k if i else 1)*(k if j else 1)
                    # Exact dyadic readback, then divide out the tag scales.
                    a,b=(grid(-F.from_float(float.fromhex(v))/factor) for v in (x,y))
                    err=max(err,magnitude(plus(z,(a,b))))
            totals[m][int(h>=192)]+=peak
            errors[m]+=err
    for m,(W,T) in enumerate(totals):
        w,u,t=map(F,caps[m])
        print("Frequency row",m,"W,U,T fractions of caps",
              *(round(float(x),6) for x in (W/w,errors[m]*10**13/u,T*10**15/t)))
        assert W<w and T<t/10**15 and errors[m]<u/10**13,m
    print("All five W, U and T bounds enclose the independently powered frequency boxes and converted centres.")


if __name__=='__main__':
    assert __debug__
    check(Path(sys.argv[1]),Path(sys.argv[2]))
