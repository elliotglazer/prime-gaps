"""Independent audit of the 158 single-site transform. Run with assertions.
Uses Rodrigues polynomials, interval quadrature and integer complex powers.
No frozen program or reference numerical results enter the integrand.
"""
from fractions import Fraction as F
from math import factorial, comb
from pathlib import Path
from check_grid import I, D, grid, pi, rotation, exp, log, self_test
import sys

assert __debug__
root=Path(__file__).resolve().parent.parent/'computations/team/H32/gap158-v1/sources/team/H32'
Q=1<<130
pairs=[(a,b) for a in range(4) for b in range(a+1)]

def isolate(n,x0,w0):
    # 2^n n! P_n is the nth derivative of (x^2-1)^n.
    coeff=[0]*(n+1)
    for j in range((n+1)//2,n+1):
        coeff[2*j-n]=(-1)**(n-j)*comb(n,j)*factorial(2*j)//factorial(2*j-n)
    def poly(y):
        acc=0
        for c in reversed(coeff):acc=acc*y+c
        return acc
    lo,hi=F(x0-1,10**18),F(x0+1,10**18)
    assert -1<lo<hi<1 and poly(lo)*poly(hi)<0
    sign=poly(lo)>0
    for _ in range(132):
        m=(lo+hi)/2
        if (poly(m)>0)==sign:lo=m
        else:hi=m
    assert poly(lo)*poly(hi)<=0
    x=I(grid(lo).lo,grid(hi).hi)
    derivative=0
    for j in range(n,0,-1):derivative=derivative*x+j*coeff[j]
    derivative/=2**n*factorial(n)
    weight=2/((1-x*x)*derivative**2)
    assert abs(weight*10**18-w0)<1 and weight>0
    return x,weight

def nodes():
    lines=iter((root/'hat35gauss.dat').read_text().splitlines())
    for n in [12,14,16,20,24]:
        assert int(next(lines))==n
        rule=[]
        prev=-10**18
        for _ in range(n):
            x,w=map(int,next(lines).split())
            assert prev+2<x
            prev=x
            rule.append(isolate(n,x,w))
        if n==16:used=rule
    assert next(lines,None) is None
    print("86 nodes isolated and 86 weights checked by the derivative formula",flush=True)
    return used

def approx(z):
    # Truncate the lower endpoint, then verify the whole interval.
    k=(z.lo*Q)//D
    assert abs(z*Q-k)<2
    return k

def calculate(file):
    self_test()
    rule=nodes()
    Y=grid(2866)/10000
    cap=grid(14825)/100000
    c=grid(23680632001327476)/10**15
    b=grid(12950966720631120)/10**15
    # A complex rotation has Euclidean error <= 3/Q. Rounding each
    # complex product down costs <= 2/Q. At modulus <= 2 the error
    # grows by <= 8/Q per step using the exact unit rotation.
    # A real node coefficient has magnitude < 1, error < 2/Q.
    # Retain Q^2 scale on products, no rounding in any accumulation.
    # For 18352 nodes the accumulated error is < 10^-27 per component.
    assert 18352*(800*8+4)*10**27<Q
    sums=[[0]*20 for _ in range(801)]
    mass=grid(0)
    for j in range(1147):
        left=grid(j)/4000
        right=grid(j+1)/4000 if j<1146 else Y
        width=(right-left)/2
        for x,w in rule:
            t=left+width*(1+x)
            density=1 if j<593 else 1-log(t/cap)
            g=c*exp(-b*t/2)*((grid(982)/1000)/(1+164*t/Y)+(grid(18)/1000)/(1+t/(10*Y)))
            wt=w*width*density*g**2
            mass+=wt
            wt*=exp(-34*t)
            u=(100*t-1)/(100*t+1)
            phi=(1,u,(3*u**2-1)/2,(5*u**3-3*u)/2)
            coeff=[approx(wt*phi[a]*phi[b1]) for a,b1 in pairs]
            assert all(abs(k)<Q-2 for k in coeff)
            angle=2*pi*t
            cos,sin=rotation(angle)
            x0=approx(cos);y0=approx(-sin)
            x1=Q;y1=0
            for s in sums:
                for ix,v in enumerate(coeff):
                    s[ix]+=x1*v
                    s[ix+10]+=y1*v
                x1,y1=(x1*x0-y1*y0)//Q,(x1*y0+y1*x0)//Q
        if j%300==0:print('panels',j,flush=True)
    assert abs(mass-grid('1.00002630904538'))+grid('1e-18')<grid('3e-14')
    print("mass",float(mass.upper()))
    # Taylor bound on disks of radius .001 on each side of the cap.
    # Exactness to 31 and positivity give twice the integral-length
    # times the remainder. Bound the continuation used on each panel.
    # Re(t) >= -.001. On the right of the cap the complex logarithm
    # is bounded by log(.2876/.14825) + .001/.14725 < 1.
    r=grid(1)/1000
    assert c*exp(b*r/2)/(1-164*r/Y)<60
    u=(1+100*r)/(1-100*r)
    assert (5*u**3+3*u)/2<7 and (3*u**2+1)/2<7
    assert (Y+r)/cap<exp(grid(7)/10) and cap/(cap-r)<exp(grid(7)/10)
    assert r/(cap-r)<grid(1)/10
    assert exp(34*r+2*pi*800*r)<200
    assert F(593,4000)==F(14825,100000)
    tail=2*F(2866,10000)*60**2*7**2*2*200*F(1,8)**32/F(7,8)
    assert tail<F(1,10**18)
    raw=file.read_text().splitlines()
    assert len(raw)==801*16
    worst=(F(0),None)
    for ix,line in enumerate(raw):
        h,r=divmod(ix,16)
        a,b=divmod(r,4)
        k=pairs.index((max(a,b),min(a,b)))
        re,er,im,ei=map(F,line.split())
        for i,mid,rad in [(k,re,er),(k+10,im,ei)]:
            diff=abs(F(sums[h][i],Q*Q)-mid)+F(1,10**27)+tail
            assert 0<diff<rad,(ix,i,float(diff),float(rad))
            if diff/rad>worst[0]:worst=diff/rad,(h,a,b,i>=10)
    print("All 25632 component bounds contain the independent intervals")
    print("Largest fraction of radius used",float(worst[0]),worst[1])

if __name__=='__main__':
    calculate(Path(sys.argv[1]))
